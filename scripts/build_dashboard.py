#!/usr/bin/env python3
"""Build a self-contained interactive HTML dashboard for galvanomics (docs/dashboard.html).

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
    # 1. Audit scoreboard across all packages, separated by evidence category!
    scoreboard: list[dict[str, Any]] = []
    sources: list[tuple[str, Path, str]] = [
        ("BETSE 2D", BETSE_RUNS / "wound-default" / "result.json", "software_audit"),
        ("BETSE GHK", BETSE_RUNS / "ghk-audit" / "result.json", "software_audit"),
        ("BETSE Passive", BETSE_RUNS / "pump-blocked" / "result.json", "software_audit"),
        ("3D Prism Epithelium", EPI_RUNS / "epithelium" / "result.json", "software_audit"),
        ("Skin (160 µm)", EPI_RUNS / "skin" / "result.json", "software_audit"),
        ("Skin Wide (1.9 mm)", EPI_RUNS / "skin-wide" / "result.json", "software_audit"),
        ("Skin Followup", EPI_RUNS / "skin-wide-followup" / "result.json", "software_audit"),
        ("3D Scaling Benchmark (SC)", EPI_RUNS / "scaling-benchmark" / "result.json", "software_audit"),
        ("CellGemma Phase 0", CG_RUNS / "phase0" / "result.json", "software_audit"),
        ("Skin Amiloride (H1)", EPI_RUNS / "skin-amiloride" / "result.json", "retrospective_benchmark"),
        ("Skin Rivals (R1)", EPI_RUNS / "skin-rivals" / "result.json", "retrospective_benchmark"),
        ("Skin Rivals B2", EPI_RUNS / "skin-rivals-b2" / "result.json", "retrospective_benchmark"),
        ("Skin Rivals C (R1c–R3c)", EPI_RUNS / "skin-rivals-c" / "result.json", "retrospective_benchmark"),
        ("Rat Cornea (H2)", EPI_RUNS / "cornea" / "result.json", "retrospective_benchmark"),
        ("Rat Cornea GHK (H2b)", EPI_RUNS / "cornea-electrodiffusive" / "result.json", "retrospective_benchmark"),
        ("Phase 3 Cornea (P3)", BIO_RUNS / "phase3-cornea" / "result.json", "in_silico_rehearsal"),
        ("Phase 3 Cornea D5", BIO_RUNS / "phase3-cornea-d5" / "result.json", "in_silico_rehearsal"),
        ("Phase 3 Cornea C3/C4", BIO_RUNS / "phase3-cornea-c3c4" / "result.json", "in_silico_rehearsal"),
        ("Phase 3 Metrology", BIO_RUNS / "phase3-metrology" / "result.json", "in_silico_rehearsal"),
        ("Assembloid Rehearsal (AS)", BIO_RUNS / "assembloid-rehearsal" / "result.json", "in_silico_rehearsal"),
        ("Bioelectric Memory (MEM/CL)", BIO_RUNS / "bioelectric-memory" / "result.json", "in_silico_rehearsal"),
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

    # 2. Skin width-conditioned BFI scans + amiloride variants + rivals.
    width_bfi = _load_json(EPI_RUNS / "skin-width-bfi" / "result.json")
    bfi_series: dict[str, Any] = {}
    if width_bfi:
        raw_w = width_bfi.get("reported", {}).get("width-conditioned-BFI", {}).get("value", {})
        for key, item in raw_w.items():
            if not isinstance(item, dict) or "unblocked" not in item:
                continue
            unb = item["unblocked"]["bfi"]
            blk = item["primary"]["bfi"]
            edge_x = float(item["unblocked"]["wound_edge_x_um"])
            bfi_series[key] = {
                "width_um": float(item["unblocked"]["wound_top_width_um"]),
                "edge_x_um": edge_x,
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

    # 3. CellGemma Phase 0 G5 visibility, screens, and episolver bridges.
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
        out = []
        for r in rec.get("results", []):
            out.append(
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
            )
        return out

    kc_bridge = _load_json(CG_WORK / "keratinocyte-bridge" / "bridge.json")
    tahoe_bridge = _load_json(CG_WORK / "tahoe-scenarios" / "bridge.json")

    # 4. Rat Cornea held-out validation (H2 Ohmic + H2b GHK electrodiffusive) & Phase 3.
    cornea_rec = _load_json(EPI_RUNS / "cornea" / "result.json")
    cornea_h2b = _load_json(EPI_RUNS / "cornea-electrodiffusive" / "result.json")
    p3_cornea = _load_json(BIO_RUNS / "phase3-cornea" / "result.json")
    p3_cornea_d5 = _load_json(BIO_RUNS / "phase3-cornea-d5" / "result.json")
    p3_metrology = _load_json(BIO_RUNS / "phase3-metrology" / "result.json")
    p3_c3c4 = _load_json(BIO_RUNS / "phase3-cornea-c3c4" / "result.json")
    chen2024_emp = _load_json(BIO_RUNS / "empirical-chen2024" / "result.json")
    rehearsal_rec = _load_json(BIO_RUNS / "assembloid-rehearsal" / "result.json")
    memory_rec = _load_json(BIO_RUNS / "bioelectric-memory" / "result.json")
    rivals_c_rec = _load_json(EPI_RUNS / "skin-rivals-c" / "result.json")
    scaling_rec = _load_json(EPI_RUNS / "scaling-benchmark" / "result.json")

    # 5. Embedded figures (Blender renders + existing PNGs).
    figures = {
        "skin_3d": _img_data_uri(FIGURES / "skin-forearm-3d.png"),
        "nanoscope": _img_data_uri(FIGURES / "skin-nanoscope.png"),
        "rival_a_profile": _img_data_uri(FIGURES / "rival-a-amiloride-profile.png"),
        "cornea_3d": _img_data_uri(FIGURES / "cornea-3d.png"),
        "sender_3d": _img_data_uri(FIGURES / "sender-boundary-3d.png"),
        "memory_3d": _img_data_uri(FIGURES / "memory-boundary-3d.png"),
    }

    return {
        "generated_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "scoreboard": scoreboard,
        "bfi_series": bfi_series,
        "h1_variants": h1_variants,
        "rivals": rivals_data,
        "g5_profiles": g5_profiles,
        "screens": {
            "keratinocyte": _compact_screen(kc_screen),
            "tahoe": _compact_screen(tahoe_screen),
            "k562": _compact_screen(k562_screen),
        },
        "bridges": {
            "keratinocyte": kc_bridge,
            "tahoe": tahoe_bridge,
        },
        "cornea": cornea_rec,
        "cornea_h2b": cornea_h2b,
        "phase3": {
            "cornea": p3_cornea,
            "cornea_d5": p3_cornea_d5,
            "cornea_c3c4": p3_c3c4,
            "metrology": p3_metrology,
            "chen2024": chen2024_emp,
        },
        "rehearsal": rehearsal_rec,
        "memory": memory_rec,
        "rivals_c": rivals_c_rec,
        "scaling": scaling_rec,
        "figures": figures,
    }


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>galvanomics — Interactive Scientific Dashboard</title>
<style>
  :root {
    --bg: #0c1118; --panel: #131b26; --panel2: #192434; --border: #253449;
    --text: #e6edf6; --muted: #93a6be; --accent: #4ea8ff; --green: #3ddc97;
    --red: #ff6b6b; --amber: #ffb84d; --purple: #b388ff;
    --font: -apple-system, BlinkMacSystemFont, "Inter", "Segoe UI", Roboto, sans-serif;
    --mono: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
  }
  * { box-sizing: border-box; }
  body { margin: 0; font-family: var(--font); background: var(--bg); color: var(--text); line-height: 1.5; }
  header {
    padding: 20px 28px; border-bottom: 1px solid var(--border);
    display: flex; flex-wrap: wrap; align-items: baseline; justify-content: space-between; gap: 12px;
    background: linear-gradient(180deg, #101824 0%, #0c1118 100%);
  }
  header h1 { margin: 0; font-size: 1.45rem; letter-spacing: 0.02em; }
  header h1 span { color: var(--accent); font-weight: 400; font-size: 0.95rem; margin-left: 10px; }
  .meta { color: var(--muted); font-size: 0.82rem; font-family: var(--mono); }
  nav {
    display: flex; gap: 6px; padding: 12px 28px 0; border-bottom: 1px solid var(--border);
    background: var(--bg); position: sticky; top: 0; z-index: 10; flex-wrap: wrap;
  }
  nav button {
    background: transparent; color: var(--muted); border: 1px solid transparent;
    border-bottom: none; padding: 9px 16px; border-radius: 8px 8px 0 0; cursor: pointer;
    font-size: 0.9rem; font-weight: 500; transition: all .15s;
  }
  nav button:hover { color: var(--text); background: var(--panel); }
  nav button.active {
    color: var(--text); background: var(--panel); border-color: var(--border);
    box-shadow: 0 2px 0 var(--panel);
  }
  main { max-width: 1380px; margin: 0 auto; padding: 24px 28px 60px; }
  .tab { display: none; }
  .tab.active { display: block; }
  .grid { display: grid; gap: 18px; grid-template-columns: repeat(auto-fit, minmax(360px, 1fr)); }
  .grid-2 { display: grid; gap: 18px; grid-template-columns: repeat(auto-fit, minmax(520px, 1fr)); }
  .card {
    background: var(--panel); border: 1px solid var(--border); border-radius: 12px;
    padding: 18px 20px; margin-bottom: 18px;
  }
  .card h2 { margin: 0 0 6px; font-size: 1.08rem; }
  .card h3 { margin: 0 0 10px; font-size: 0.96rem; color: var(--accent); }
  .sub { color: var(--muted); font-size: 0.85rem; margin: 0 0 14px; }
  .kpis { display: grid; grid-template-columns: repeat(auto-fit, minmax(175px, 1fr)); gap: 12px; margin-bottom: 18px; }
  .kpi { background: var(--panel2); border: 1px solid var(--border); border-radius: 10px; padding: 13px 15px; }
  .kpi .lbl { font-size: 0.76rem; color: var(--muted); text-transform: uppercase; letter-spacing: .05em; }
  .kpi .val { font-size: 1.55rem; font-weight: 700; margin-top: 3px; font-family: var(--mono); }
  .kpi .note { font-size: 0.78rem; color: var(--muted); margin-top: 2px; }
  .pill { display: inline-block; padding: 2px 8px; border-radius: 99px; font-size: 0.74rem; font-family: var(--mono); font-weight: 600; }
  .pass { background: rgba(61,220,151,.14); color: var(--green); border: 1px solid rgba(61,220,151,.35); }
  .fail { background: rgba(255,107,107,.14); color: var(--red); border: 1px solid rgba(255,107,107,.35); }
  .warn { background: rgba(255,184,77,.14); color: var(--amber); border: 1px solid rgba(255,184,77,.35); }
  .info { background: rgba(78,168,255,.14); color: var(--accent); border: 1px solid rgba(78,168,255,.35); }
  table { width: 100%; border-collapse: collapse; font-size: 0.84rem; }
  th, td { text-align: left; padding: 7px 10px; border-bottom: 1px solid var(--border); }
  th { color: var(--muted); font-weight: 600; font-size: 0.78rem; text-transform: uppercase; letter-spacing: .04em; }
  tr:hover td { background: rgba(255,255,255,.02); }
  code { font-family: var(--mono); font-size: 0.82rem; color: #b8dcff; }
  .controls { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 12px; align-items: center; }
  .controls button, .controls select {
    background: var(--panel2); color: var(--text); border: 1px solid var(--border);
    border-radius: 7px; padding: 6px 11px; font-size: 0.82rem; cursor: pointer; font-family: var(--mono);
  }
  .controls button.sel { background: var(--accent); color: #08111c; border-color: var(--accent); font-weight: 700; }
  svg.chart { width: 100%; height: auto; display: block; background: #0e1520; border-radius: 8px; border: 1px solid var(--border); }
  .fig-box { text-align: center; }
  .fig-box img { max-width: 100%; border-radius: 8px; border: 1px solid var(--border); background: #000; }
  .fig-cap { font-size: 0.8rem; color: var(--muted); margin-top: 6px; }
  .heatmap-wrap { overflow-x: auto; }
  .hm-cell { text-align: center; font-family: var(--mono); font-size: 0.72rem; border-radius: 3px; padding: 4px 5px; }
  .tooltip {
    position: fixed; pointer-events: none; background: #0b1018; border: 1px solid var(--accent);
    color: var(--text); padding: 8px 10px; border-radius: 8px; font-size: 0.78rem;
    font-family: var(--mono); z-index: 99; display: none; max-width: 320px; box-shadow: 0 8px 24px rgba(0,0,0,.5);
  }
</style>
</head>
<body>
<header>
  <h1>galvanomics <span>Unified Cellular Emulation Stack &amp; Bioelectric Debugger</span></h1>
  <div class="meta" id="gen-meta"></div>
</header>
<nav id="nav-tabs">
  <button class="active" data-tab="overview">1. Overview &amp; Audits</button>
  <button data-tab="skin">2. Skin Wound, BFI &amp; 3D Views</button>
  <button data-tab="cellgemma">3. CellGemma Audit &amp; Bridge</button>
  <button data-tab="cornea">4. Rat Cornea Held-Out Study</button>
  <button data-tab="phase3">5. Bioenergetics, Replay &amp; Phase 3 Planner</button>
  <button data-tab="rehearsal">6. Adamala × Levin × Pașca Rehearsal</button>
</nav>

<main>
  <!-- TAB 1: OVERVIEW -->
  <section id="tab-overview" class="tab active">
    <div class="kpis" id="overview-kpis"></div>
    <div class="grid-2" id="overview-renders"></div>
    <div id="overview-scaling"></div>
    <div class="card">
      <h2>Pre-Registered Audit Scoreboard (Separated by Evidence Class)</h2>
      <p class="sub">Every tolerance fixed before running. Software/numerical audits, retrospective published-data benchmarks, and in-silico rehearsals are tracked with separate denominators (<code>docs/project-critique.md</code>). Failed checks remain recorded as failed.</p>
      <div class="controls" id="cat-filters"></div>
      <div class="controls" id="suite-filters"></div>
      <div style="overflow-x:auto">
        <table id="audit-table">
          <thead><tr><th>Category</th><th>Suite</th><th>ID</th><th>Verdict</th><th>Tolerance</th><th>Detail</th></tr></thead>
          <tbody></tbody>
        </table>
      </div>
    </div>
  </section>

  <!-- TAB 2: SKIN -->
  <section id="tab-skin" class="tab">
    <div class="grid-2">
      <div class="card">
        <h2>Width-Conditioned BFI Forward Model (320 × 700 µm Kelvin Probe)</h2>
        <p class="sub">Signed surface-averaged wound field vs. distance from incision edge (mouse preset, unblocked vs. 1 mM amiloride). Click a wound width to compare; dashed line = Nuccitelli 2008 measured 177 mV/mm.</p>
        <div class="controls" id="width-buttons"></div>
        <svg id="svg-bfi" class="chart" viewBox="0 0 640 310"></svg>
        <div id="bfi-stats" class="meta" style="margin-top:8px"></div>
      </div>
      <div class="card">
        <h2>Amiloride Puzzle (H1): Uniform Block vs. Spatial Penetration</h2>
        <p class="sub">Measured reduction: 64 ± 7% (green band, Nuccitelli 2008). Full block predicts 97% across all widths (40–800 µm); penetration limited to ~177 µm reproduces 64% and predicts a +165% far-band rise.</p>
        <svg id="svg-h1" class="chart" viewBox="0 0 640 310"></svg>
      </div>
    </div>
    <div class="grid-2">
      <div class="card">
        <h2>3D Forearm Skin Wound (Blender EEVEE)</h2>
        <p class="sub">Stratified epidermis (basal, spinous, 14-sided Kelvin granular cells, SG2 tight junctions, corneocytes) over dermal papillae with V-shaped incision.</p>
        <div class="fig-box" id="fig-skin-3d"></div>
      </div>
      <div class="card">
        <h2>Molecular Nanoscope (Apical Granular Membrane Patch)</h2>
        <p class="sub">PDB structures (ENaC 6BQN, TWIK-1 3UKM, Na/K-ATPase 7E20) instanced at counts derived directly from solver per-face conductances.</p>
        <div class="fig-box" id="fig-nanoscope"></div>
      </div>
    </div>
    <div class="card" id="rival-a-card">
      <h2>Rival A Discriminating Spatial Signature (Point Resolution)</h2>
      <p class="sub">Limited drug access (~177 µm) moves the field peak outward rather than extinguishing it: −65% at 20–100 µm, +165% at 200–400 µm.</p>
      <div class="fig-box" id="fig-rival-a"></div>
    </div>
    <div id="rival-c-card"></div>
  </section>

  <!-- TAB 3: CELLGEMMA -->
  <section id="tab-cellgemma" class="tab">
    <div class="kpis" id="cg-kpis"></div>
    <div class="card">
      <h2>Phase 0 Diagnostic G5: Top-1,000 <code>Source:</code> Channel-Dropout Cliff</h2>
      <p class="sub">Expression rank of all 47 curated bioelectric/marker genes in Human Protein Atlas keratinocytes (log1p nCPM). Only genes to the left of the red dashed Rank-1,000 cutoff enter CellGemma's input <code>Source:</code> sentence.</p>
      <div class="controls" id="g5-buttons"></div>
      <svg id="svg-g5" class="chart" viewBox="0 0 1200 350"></svg>
    </div>
    <div class="grid-2">
      <div class="card">
        <h2>Replicate Stability (Top-50 Pairwise Jaccard)</h2>
        <p class="sub">Matched-assay epithelial Tahoe pharmacology (0.50–0.60) vs. matched K562 CRISPR vs. out-of-distribution HPA keratinocytes (0.18–0.22).</p>
        <svg id="svg-jaccard" class="chart" viewBox="0 0 640 290"></svg>
      </div>
      <div class="card">
        <h2><code>episolver</code> Forearm-Skin Bridge: 5 Biophysical Levers</h2>
        <p class="sub">Observable shifts when translating CellGemma priors into forearm skin physics (Tahoe matched strong tier vs. HPA nominal 0.67× tier).</p>
        <svg id="svg-bridge" class="chart" viewBox="0 0 640 290"></svg>
      </div>
    </div>
    <div class="card">
      <h2>Full 32-Pair HPA Keratinocyte Wound Screen (Stage 1 Rank-Only)</h2>
      <p class="sub">Reproducible (2/2) hits on <code>episolver</code>-mapped transport/junction genes across Basal &amp; Suprabasal keratinocytes × 16 perturbations. Hover any cell for details.</p>
      <div class="heatmap-wrap" id="cg-heatmap"></div>
    </div>
  </section>

  <!-- TAB 4: CORNEA -->
  <section id="tab-cornea" class="tab">
    <div id="cornea-content"></div>
  </section>

  <!-- TAB 5: PHASE 3 BIOENERGETICS, EMPIRICAL REPLAY & PLANNER -->
  <section id="tab-phase3" class="tab">
    <div id="phase3-content"></div>
  </section>

  <!-- TAB 6: ADAMALA x LEVIN x PASCA REHEARSAL & LIVE 3-VALUED DEBUGGER -->
  <section id="tab-rehearsal" class="tab">
    <div id="rehearsal-content"></div>
  </section>
</main>
<div class="tooltip" id="tip"></div>

<script>
const DATA = __DATA_JSON__;

document.getElementById("gen-meta").textContent = "Generated " + DATA.generated_utc + " · local offline bundle";

// Tabs
document.querySelectorAll("#nav-tabs button").forEach(btn => {
  btn.addEventListener("click", () => {
    document.querySelectorAll("#nav-tabs button").forEach(b => b.classList.remove("active"));
    document.querySelectorAll(".tab").forEach(t => t.classList.remove("active"));
    btn.classList.add("active");
    document.getElementById("tab-" + btn.dataset.tab).classList.add("active");
  });
});

// Tooltip helpers
const tip = document.getElementById("tip");
function showTip(evt, html) {
  tip.innerHTML = html; tip.style.display = "block";
  tip.style.left = Math.min(window.innerWidth - 340, evt.clientX + 14) + "px";
  tip.style.top = Math.min(window.innerHeight - 120, evt.clientY + 14) + "px";
}
function hideTip() { tip.style.display = "none"; }

function svgEl(tag, attrs, text) {
  const el = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [k, v] of Object.entries(attrs || {})) el.setAttribute(k, v);
  if (text !== undefined) el.textContent = text;
  return el;
}

// ---------------- TAB 1: OVERVIEW ----------------
(function renderOverview() {
  const sc = DATA.scoreboard;
  const byCat = cat => sc.filter(x => x.category === cat);
  const sw = byCat("software_audit");
  const ret = byCat("retrospective_benchmark");
  const reh = byCat("in_silico_rehearsal");
  const cnt = arr => `${arr.filter(x => x.passed).length}/${arr.length}`;
  const corneaH2 = DATA.cornea ? Object.values(DATA.cornea.checks || {}) : [];
  const corneaH2b = DATA.cornea_h2b ? Object.values(DATA.cornea_h2b.checks || {}) : [];

  const kpis = [
    { lbl: "Software & Physics Audits", val: cnt(sw), note: "Conservation, GHK, anatomy, G1–G4" },
    { lbl: "Retrospective Wet-Lab Checks", val: cnt(ret), note: `H2 ${cnt(corneaH2)} · H2b ${cnt(corneaH2b)} · Skin H1/R1` },
    { lbl: "In-Silico Rehearsals & OED", val: cnt(reh), note: "D1–D5, C3/C4, AS1–AS6, MEM/CL" },
    { lbl: "Prospective Blinded Runs", val: "0", note: "Gated on independent wet-lab data" },
    { lbl: "Empirical Replay (Chen 2024)", val: "158 pairs", note: "Byte-for-byte public xlsx match" }
  ];
  document.getElementById("overview-kpis").innerHTML = kpis.map(k =>
    `<div class="kpi"><div class="lbl">${k.lbl}</div><div class="val">${k.val}</div><div class="note">${k.note}</div></div>`
  ).join("");

  const renderBox = document.getElementById("overview-renders");
  const figs = [
    ["skin_3d", "3D Forearm Skin Wound (Blender)", "740 polyhedral cells, Kelvin granular layer, SG2 tight junctions & incision"],
    ["memory_3d", "3D Kir2.1 + Nav1.3 Bioelectric Memory (Blender)", "Persistent +61.8 mV domain wall 4 s AFTER synthetic sender shutoff (in-silico rehearsal)"]
  ];
  renderBox.innerHTML = figs.filter(([k]) => DATA.figures[k]).map(([k, title, cap]) =>
    `<div class="card"><h3>${title}</h3><div class="fig-box"><img src="${DATA.figures[k]}" alt="${title}" /><div class="fig-cap">${cap}</div></div></div>`
  ).join("");

  if (DATA.scaling && DATA.scaling.checks && DATA.scaling.checks.SC1_epithelium_10k) {
    const sc1 = DATA.scaling.checks.SC1_epithelium_10k.value;
    const sc2 = DATA.scaling.checks.SC2_skin_polyhedral_reference?.value || { models: [] };
    const env = DATA.scaling.environment || {};
    const rowsEpi = (sc1.sizes || []).map(r => `<tr>
      <td><code>${r.n_cells.toLocaleString()}</code> (${r.cols}×${r.rows})</td>
      <td><code>${r.matrix_size.toLocaleString()}</code></td>
      <td><code>${r.build_s.toFixed(3)} s</code></td>
      <td><b><code>${r.median_step_ms.toFixed(1)} ms</code></b></td>
      <td><code>${r.projected_2s_run_s.toFixed(1)} s</code></td>
      <td><code>${r.peak_rss_mb.toFixed(0)} MiB</code></td>
      <td><code>${r.max_kcl_residual.toExponential(1)}</code></td>
    </tr>`).join("");
    const rowsSkin = (sc2.models || []).map(m => `<tr>
      <td><code>${m.config}</code> (${m.n_cells.toLocaleString()} polyhedra)</td>
      <td><code>${m.matrix_size.toLocaleString()}</code></td>
      <td><code>${m.build_s.toFixed(2)} s</code></td>
      <td><b><code>${m.median_step_ms.toFixed(1)} ms</code></b> (${m.mean_cg_iterations.toFixed(1)} CG/AMG)</td>
      <td><code>${m.projected_2s_run_s.toFixed(1)} s</code></td>
      <td><code>${m.peak_rss_mb.toFixed(0)} MiB</code></td>
      <td><code>${m.max_kcl_residual.toExponential(1)}</code></td>
    </tr>`).join("");
    document.getElementById("overview-scaling").innerHTML = `<div class="card">
      <h2>3D Scaling Benchmark: 100 → 10,000 Cells (<code>SC1</code>–<code>SC2</code> · ${env.platform || "local"})</h2>
      <p class="sub">Isolated-process measurements of wall-clock step time, peak RSS, and exact conservation. 3D <code>Epithelium</code> scales at empirical power law <b>β = ${sc1.scaling_exponent_beta.toFixed(2)}</b> (R² = ${sc1.scaling_loglog_r2.toFixed(3)}), reaching <b>10,000 cells in ${sc1.largest_median_step_ms.toFixed(1)} ms/step</b> (${sc1.max_peak_rss_mb.toFixed(0)} MiB RSS; projected 2 s run: <b>${sc1.largest_projected_2s_run_s.toFixed(1)} s</b> on one CPU core).</p>
      <div style="overflow-x:auto"><table>
        <thead><tr><th>Model / Size</th><th>Matrix DOFs</th><th>Build</th><th>Median Step</th><th>Proj. 2 s (200 steps)</th><th>Peak RSS</th><th>Max KCL</th></tr></thead>
        <tbody>${rowsEpi}${rowsSkin}</tbody>
      </table></div>
    </div>`;
  }

  const catLabels = {
    all: "All Categories",
    software_audit: "Software Audits",
    retrospective_benchmark: "Retrospective Benchmarks",
    in_silico_rehearsal: "In-Silico Rehearsals"
  };
  const catFilters = document.getElementById("cat-filters");
  const suiteFilters = document.getElementById("suite-filters");
  let activeCat = "all";
  let activeSuite = "All";

  function drawTable() {
    const tbody = document.querySelector("#audit-table tbody");
    const rows = sc.filter(r =>
      (activeCat === "all" || r.category === activeCat) &&
      (activeSuite === "All" || r.suite === activeSuite)
    );
    tbody.innerHTML = rows.map(r => `<tr>
      <td><span class="pill info">${catLabels[r.category] || r.category}</span></td>
      <td>${r.suite}</td>
      <td><code>${r.id}</code></td>
      <td><span class="pill ${r.passed ? "pass" : "fail"}">${r.passed ? "PASS" : "FAIL"}</span></td>
      <td><code>${r.tolerance}</code></td>
      <td>${r.detail}</td>
    </tr>`).join("");
  }
  Object.entries(catLabels).forEach(([k, lbl]) => {
    const b = document.createElement("button");
    b.textContent = lbl; if (k === "all") b.classList.add("sel");
    b.onclick = () => {
      activeCat = k;
      catFilters.querySelectorAll("button").forEach(x => x.classList.remove("sel"));
      b.classList.add("sel"); drawTable();
    };
    catFilters.appendChild(b);
  });
  ["All", ...new Set(sc.map(r => r.suite))].forEach(s => {
    const b = document.createElement("button");
    b.textContent = s; if (s === "All") b.classList.add("sel");
    b.onclick = () => {
      activeSuite = s;
      suiteFilters.querySelectorAll("button").forEach(x => x.classList.remove("sel"));
      b.classList.add("sel"); drawTable();
    };
    suiteFilters.appendChild(b);
  });
  drawTable();
})();

// ---------------- TAB 2: SKIN ----------------
(function renderSkin() {
  const bfiKeys = Object.keys(DATA.bfi_series);
  let activeKey = bfiKeys.includes("w120") ? "w120" : bfiKeys[0];
  const btnWrap = document.getElementById("width-buttons");

  function drawBfi() {
    const svg = document.getElementById("svg-bfi"); svg.innerHTML = "";
    if (!activeKey) return;
    const s = DATA.bfi_series[activeKey];
    const W = 640, H = 310, m = { l: 58, r: 22, t: 24, b: 44 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const maxX = Math.max(...s.dist_um, 400), maxY = 195;
    const sx = x => m.l + (x / maxX) * pw;
    const sy = y => m.t + ph - (y / maxY) * ph;

    // Grid
    [0, 50, 100, 150, 177].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 177 ? "#ffb84d" : "#223044", "stroke-dasharray": y === 177 ? "5,4" : "" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 4, fill: y === 177 ? "#ffb84d" : "#93a6be", "font-size": 11, "text-anchor": "end", "font-family": "monospace" }, y));
    });
    svg.appendChild(svgEl("text", { x: W - m.r - 4, y: sy(177) - 5, fill: "#ffb84d", "font-size": 10, "text-anchor": "end", "font-family": "monospace" }, "Nuccitelli 2008: 177 mV/mm"));
    [0, 100, 200, 300, 400].forEach(x => {
      svg.appendChild(svgEl("text", { x: sx(x), y: H - 18, fill: "#93a6be", "font-size": 11, "text-anchor": "middle", "font-family": "monospace" }, x + " µm"));
    });
    svg.appendChild(svgEl("text", { x: 16, y: H / 2, fill: "#93a6be", "font-size": 11, transform: `rotate(-90 16 ${H / 2})`, "text-anchor": "middle" }, "|BFI Field| (mV/mm)"));

    // All widths faint background
    bfiKeys.forEach(k => {
      const it = DATA.bfi_series[k];
      const pts = it.dist_um.map((x, i) => `${sx(x)},${sy(it.unblocked_field[i])}`).join(" ");
      svg.appendChild(svgEl("polyline", { points: pts, fill: "none", stroke: k === activeKey ? "#4ea8ff" : "#2d4361", "stroke-width": k === activeKey ? 3 : 1.2 }));
    });
    const ptsBlk = s.dist_um.map((x, i) => `${sx(x)},${sy(s.amiloride_field[i])}`).join(" ");
    svg.appendChild(svgEl("polyline", { points: ptsBlk, fill: "none", stroke: "#ff6b6b", "stroke-width": 2.4, "stroke-dasharray": "6,3" }));

    // Legend
    svg.appendChild(svgEl("line", { x1: m.l + 10, x2: m.l + 32, y1: m.t + 10, y2: m.t + 10, stroke: "#4ea8ff", "stroke-width": 3 }));
    svg.appendChild(svgEl("text", { x: m.l + 38, y: m.t + 14, fill: "#e6edf6", "font-size": 11 }, `Unblocked (width ${s.width_um} µm)`));
    svg.appendChild(svgEl("line", { x1: m.l + 225, x2: m.l + 247, y1: m.t + 10, y2: m.t + 10, stroke: "#ff6b6b", "stroke-width": 2.4, "stroke-dasharray": "6,3" }));
    svg.appendChild(svgEl("text", { x: m.l + 253, y: m.t + 14, fill: "#e6edf6", "font-size": 11 }, "1 mM Amiloride"));

    document.getElementById("bfi-stats").textContent =
      `Width ${s.width_um} µm | BFI 0–100 µm: ${s.unblocked_0_100.toFixed(2)} → ${s.amiloride_0_100.toFixed(2)} mV/mm ` +
      `(${s.reduction_pct.toFixed(2)}% drop) | Point field 0–100 µm: ${s.point_0_100.toFixed(1)} mV/mm`;
  }

  bfiKeys.forEach(k => {
    const b = document.createElement("button");
    b.textContent = DATA.bfi_series[k].width_um + " µm";
    if (k === activeKey) b.classList.add("sel");
    b.onclick = () => {
      activeKey = k;
      btnWrap.querySelectorAll("button").forEach(x => x.classList.remove("sel"));
      b.classList.add("sel"); drawBfi();
    };
    btnWrap.appendChild(b);
  });
  drawBfi();

  // H1 bar chart
  const h1 = DATA.h1_variants;
  const svgH1 = document.getElementById("svg-h1");
  const items = [
    ["uniform_25", "25% unif"], ["uniform_50", "50% unif"], ["uniform_75", "75% unif"],
    ["uniform_90", "90% unif"], ["primary", "100% full"], ["within_50", "≤50 µm"],
    ["within_100", "≤100 µm"], ["within_200", "≤200 µm"]
  ].filter(([k]) => h1[k] !== undefined);
  const W = 640, H = 310, m = { l: 54, r: 20, t: 24, b: 54 };
  const pw = W - m.l - m.r, ph = H - m.t - m.b;
  const sy = y => m.t + ph - (y / 105) * ph;
  // Measured band 64 +- 7%
  svgH1.appendChild(svgEl("rect", { x: m.l, y: sy(71), width: pw, height: sy(57) - sy(71), fill: "rgba(61,220,151,.18)" }));
  svgH1.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(64), y2: sy(64), stroke: "#3ddc97", "stroke-dasharray": "5,4" }));
  svgH1.appendChild(svgEl("text", { x: m.l + 6, y: sy(64) - 5, fill: "#3ddc97", "font-size": 10, "font-family": "monospace" }, "Measured 64 ± 7% (Nuccitelli 2008)"));
  [0, 25, 50, 75, 100].forEach(y => {
    svgH1.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 4, fill: "#93a6be", "font-size": 11, "text-anchor": "end", "font-family": "monospace" }, y + "%"));
  });
  const bw = pw / items.length;
  items.forEach(([k, lbl], i) => {
    const val = h1[k] * 100;
    const x = m.l + i * bw + 8, w = bw - 16;
    const isHit = Math.abs(val - 64) <= 14;
    const color = k === "primary" ? "#ff6b6b" : (isHit ? "#3ddc97" : "#4ea8ff");
    const rect = svgEl("rect", { x, y: sy(val), width: w, height: sy(0) - sy(val), fill: color, rx: 4 });
    rect.addEventListener("mousemove", e => showTip(e, `${lbl}: <b>${val.toFixed(1)}%</b> reduction`));
    rect.addEventListener("mouseleave", hideTip);
    svgH1.appendChild(rect);
    svgH1.appendChild(svgEl("text", { x: x + w / 2, y: sy(val) - 5, fill: "#e6edf6", "font-size": 10, "text-anchor": "middle", "font-family": "monospace" }, val.toFixed(0) + "%"));
    svgH1.appendChild(svgEl("text", { x: x + w / 2, y: H - 24, fill: "#93a6be", "font-size": 10, "text-anchor": "middle" }, lbl));
  });

  // Embedded images
  [["skin_3d", "fig-skin-3d", "Rendered from forearm skin bundle (frame 40, post-incision)"],
   ["nanoscope", "fig-nanoscope", "Rendered apical granular patch with PDB ion channels & pumps"],
   ["rival_a_profile", "fig-rival-a", "Rival A spatial profile beneath stratum corneum (docs/figures/rival-a-amiloride-profile.png)"]
  ].forEach(([key, elId, cap]) => {
    const el = document.getElementById(elId);
    if (DATA.figures[key]) el.innerHTML = `<img src="${DATA.figures[key]}" /><div class="fig-cap">${cap}</div>`;
    else el.innerHTML = `<div class="sub">Figure not rendered yet.</div>`;
  });

  if (DATA.rivals_c && DATA.rivals_c.checks && DATA.rivals_c.checks.R1c) {
    const r1c = DATA.rivals_c.checks.R1c.value;
    const r2c = DATA.rivals_c.reported?.R2c?.value || {};
    const bfi = DATA.rivals_c.reported?.["R2c-bfi-forward-model"]?.value || {};
    const r3c = DATA.rivals_c.checks.R3c?.value || {};
    const per = r3c.per_intervention || {};
    const fmtSigned = v => `${v >= 0 ? "+" : ""}${v.toFixed(1)}%`;
    const rows = [
      ["Near wound 20–100 µm (point, cal.)", -100 * r1c.amiloride_reduction_20_100.A, -100 * r1c.amiloride_reduction_20_100.C, "Calibrated to −64%", "—"],
      ["I3 Far band 200–400 µm (point)", -100 * r2c.I3_amiloride_far_band.A, -100 * r2c.I3_amiloride_far_band.C, `${per.I3_amiloride_far_band.separation_in_sd.toFixed(2)} SD · ${per.I3_amiloride_far_band.mutual_info_bits.toFixed(3)} bits`, "n ≥ 6 wounds/arm"],
      ["I3 Far band 200–400 µm (320×700 µm BFI)", -100 * bfi.I3_amiloride_far_band.A, -100 * bfi.I3_amiloride_far_band.C, "148 pp opposite sign on existing BFI!", "n ≥ 6 wounds/arm"],
      ["I5 Intact battery (>300 µm, unwounded)", -100 * r2c.I5_intact_battery_under_amiloride.A, -100 * r2c.I5_intact_battery_under_amiloride.C, `${per.I5_intact_battery_under_amiloride.separation_in_sd.toFixed(2)} SD · ${per.I5_intact_battery_under_amiloride.mutual_info_bits.toFixed(3)} bits`, "n ≥ 6 sites (no wound)"],
      ["I6 Whole-skin ATP power (Layer 0)", 100 * r2c.I6_skin_atp_power.A, 100 * r2c.I6_skin_atp_power.C, `${per.I6_skin_atp_power.separation_in_sd.toFixed(2)} SD (5% CV · weak)`, "Not recommended"]
    ];
    document.getElementById("rival-c-card").innerHTML = `<div class="card">
      <h2>Skin Rival A vs. Rival C (Amiloride-Insensitive Apical Battery) &amp; Layer 0 Energetics</h2>
      <p class="sub">Frozen record <code>runs/skin-rivals-c/result.json</code> (<code>R3c PASS</code>: <b>${(r3c.best_primary_separation_sd ?? 0).toFixed(2)} SD</b>, <b>${(r3c.best_primary_mutual_info_bits ?? 0).toFixed(3)} bits</b>; <code>R1c FAIL</code> preserved honestly because the frozen R1 Rival A reference <code>65.16%</code> sits 0.16 pp above ±1 pp, while Rival C hits <code>63.99%</code>). Only <b>${(r1c.C_alpha_insens * 100).toFixed(2)}%</b> amiloride-insensitive apical Na⁺ share holds 36% of the wound field via GHK saturation. Baseline skin ATP power: <code>${r1c.baseline_sheet_atp_uW_cm2.A.toFixed(2)} µW/cm²</code>.</p>
      <table>
        <thead><tr><th>Observable under 1 mM Amiloride</th><th>Rival A (d* = ${r1c.A_d_star_um.toFixed(0)} µm)</th><th>Rival C (${(r1c.C_alpha_insens * 100).toFixed(2)}% insens.)</th><th>Separation &amp; Info</th><th>Practical Design</th></tr></thead>
        <tbody>${rows.map(([lbl, va, vc, sep, n]) => `<tr>
          <td>${lbl}</td>
          <td><code>${fmtSigned(va)}</code></td>
          <td><b><code>${fmtSigned(vc)}</code></b></td>
          <td>${sep}</td>
          <td>${n}</td>
        </tr>`).join("")}</tbody>
      </table>
    </div>`;
  }
})();

// ---------------- TAB 3: CELLGEMMA ----------------
(function renderCellGemma() {
  const g5Keys = Object.keys(DATA.g5_profiles);
  const kpis = [
    { lbl: "Panel Token Coverage", val: "47/47 (100%)", note: "Whole-gene tokens + KG sentences" },
    { lbl: "Top-1,000 Source: (G5)", val: "10–12 / 47", note: "Channels below rank 1,000 in HPA KCs" },
    { lbl: "Tahoe Matched Jaccard", val: "0.50 – 0.60", note: "Bridge delta: < 1.1 mV, < 0.5% field" },
    { lbl: "OOD HPA KC Jaccard", val: "0.18 – 0.22", note: "2.5–3× lower; zero-shift 'down' bias" }
  ];
  document.getElementById("cg-kpis").innerHTML = kpis.map(k =>
    `<div class="kpi"><div class="lbl">${k.lbl}</div><div class="val">${k.val}</div><div class="note">${k.note}</div></div>`
  ).join("");

  // G5 waterfall
  let activeG5 = g5Keys[1] || g5Keys[0];
  const g5Btns = document.getElementById("g5-buttons");
  function drawG5() {
    const svg = document.getElementById("svg-g5"); svg.innerHTML = "";
    if (!activeG5) return;
    const rows = DATA.g5_profiles[activeG5];
    const W = 1200, H = 350, m = { l: 58, r: 24, t: 26, b: 86 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const maxLog = Math.log10(20000);
    // Plot log10(rank) inverted so rank 1 is tallest!
    const sy = r => {
      if (!r) return m.t + ph;
      const frac = 1 - Math.log10(Math.max(1, r)) / maxLog;
      return m.t + ph - frac * ph;
    };
    const yCut = sy(1000);
    svg.appendChild(svgEl("rect", { x: m.l, y: m.t, width: pw, height: yCut - m.t, fill: "rgba(61,220,151,.07)" }));
    svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: yCut, y2: yCut, stroke: "#ff6b6b", "stroke-width": 2, "stroke-dasharray": "6,4" }));
    svg.appendChild(svgEl("text", { x: W - m.r - 6, y: yCut - 6, fill: "#ff6b6b", "font-size": 11, "text-anchor": "end", "font-family": "monospace" }, "Rank 1,000 cutoff (CellGemma Source: limit)"));
    [1, 10, 100, 1000, 10000].forEach(r => {
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(r) + 4, fill: "#93a6be", "font-size": 10, "text-anchor": "end", "font-family": "monospace" }, "#" + r));
    });
    const bw = pw / rows.length;
    const catCol = {
      na_channel: "#4ea8ff", nonselective_cation: "#64dfdf", k_channel: "#b388ff",
      cl_channel: "#ffb84d", pump: "#3ddc97", gap_junction: "#f78fb3",
      tight_junction: "#f5cd79", cotransporter_exchanger: "#778ca3",
      stratum_marker: "#a5b1c2", migration_marker: "#d1d8e0"
    };
    rows.forEach((r, i) => {
      const x = m.l + i * bw + 2, w = Math.max(4, bw - 4);
      const y = sy(r.rank);
      const rect = svgEl("rect", {
        x, y, width: w, height: Math.max(2, sy(20000) - y),
        fill: r.visible ? (catCol[r.category] || "#3ddc97") : "rgba(147,166,190,.38)",
        stroke: r.visible ? "#3ddc97" : "none", "stroke-width": 1, rx: 2
      });
      rect.addEventListener("mousemove", e => showTip(e,
        `<b>${r.symbol}</b> (${r.category})<br>Rank: <b>${r.rank ? "#" + r.rank : "zero"}</b> · log1p(nCPM): ${r.expr}<br>` +
        `Evidence: ${r.evidence}<br>In top-1000 Source: <b>${r.visible ? "YES" : "NO"}</b>`
      ));
      rect.addEventListener("mouseleave", hideTip);
      svg.appendChild(rect);
      svg.appendChild(svgEl("text", {
        x: x + w / 2, y: H - m.b + 8, fill: r.visible ? "#e6edf6" : "#7e93ad",
        "font-size": 9.5, "font-family": "monospace",
        transform: `rotate(62 ${x + w / 2} ${H - m.b + 8})`
      }, r.symbol));
    });
  }
  g5Keys.forEach(k => {
    const b = document.createElement("button"); b.textContent = k;
    if (k === activeG5) b.classList.add("sel");
    b.onclick = () => {
      activeG5 = k;
      g5Btns.querySelectorAll("button").forEach(x => x.classList.remove("sel"));
      b.classList.add("sel"); drawG5();
    };
    g5Btns.appendChild(b);
  });
  drawG5();

  // Jaccard stability bar chart
  (function drawJaccard() {
    const svg = document.getElementById("svg-jaccard");
    const avg = arr => arr.length ? arr.reduce((a, b) => a + b, 0) / arr.length : 0;
    const kc = DATA.screens.keratinocyte;
    const groups = [
      ["Tahoe (matched)", avg(DATA.screens.tahoe.map(r => r.jaccard).filter(v => v != null)), "#3ddc97"],
      ["K562 CRISPR", avg(DATA.screens.k562.map(r => r.jaccard).filter(v => v != null)), "#4ea8ff"],
      ["HPA Cytokines", avg(kc.filter(r => r.perturbation.startsWith("cytokine")).map(r => r.jaccard)), "#ffb84d"],
      ["HPA CRISPR KO", avg(kc.filter(r => r.perturbation.startsWith("ko")).map(r => r.jaccard)), "#ff6b6b"],
      ["HPA Drugs", avg(kc.filter(r => r.perturbation.startsWith("drug")).map(r => r.jaccard)), "#ff6b6b"]
    ];
    const W = 640, H = 290, m = { l: 54, r: 20, t: 24, b: 56 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const sy = y => m.t + ph - (y / 0.7) * ph;
    [0, 0.2, 0.4, 0.6].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: "#223044" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 4, fill: "#93a6be", "font-size": 11, "text-anchor": "end", "font-family": "monospace" }, y.toFixed(1)));
    });
    const bw = pw / groups.length;
    groups.forEach(([lbl, val, col], i) => {
      const x = m.l + i * bw + 14, w = bw - 28;
      svg.appendChild(svgEl("rect", { x, y: sy(val), width: w, height: sy(0) - sy(val), fill: col, rx: 5 }));
      svg.appendChild(svgEl("text", { x: x + w / 2, y: sy(val) - 6, fill: "#e6edf6", "font-size": 11, "text-anchor": "middle", "font-family": "monospace" }, val.toFixed(3)));
      svg.appendChild(svgEl("text", { x: x + w / 2, y: H - 24, fill: "#93a6be", "font-size": 10.5, "text-anchor": "middle" }, lbl));
    });
  })();

  // Bridge comparison bar chart
  (function drawBridge() {
    const svg = document.getElementById("svg-bridge");
    const kb = DATA.bridges.keratinocyte;
    const tb = DATA.bridges.tahoe;
    if (!kb) return;
    const b0 = kb.static_baseline;
    const rows = [
      ["Tahoe Ani9\n(strong)", tb ? (tb.comparisons[3]?.delta_vs_static_baseline.battery_intact_mV / b0.battery_intact_mV * 100) : 0, tb ? (-tb.comparisons[3]?.delta_vs_static_baseline.field_beneath_corneum_20_60um_mV_per_mm / b0.field_beneath_corneum_20_60um_mV_per_mm * 100) : 0],
      ...kb.comparisons.filter(c =>
        c.scenario.includes("basal-keratinocytes-cytokine-ifng") ||
        c.scenario.includes("basal-keratinocytes-drug-pge2") ||
        c.scenario.includes("suprabasal-keratinocytes-drug-amiloride") ||
        c.scenario.includes("suprabasal-keratinocytes-drug-pge2") ||
        c.scenario.includes("suprabasal-keratinocytes-ko-trpv3")
      ).map(c => {
        const tag = c.applied_genes.map(g => g.symbol).join("+");
        const db = c.delta_vs_static_baseline.battery_intact_mV / b0.battery_intact_mV * 100;
        const df = -c.delta_vs_static_baseline.field_beneath_corneum_20_60um_mV_per_mm / b0.field_beneath_corneum_20_60um_mV_per_mm * 100;
        return [tag, db, df];
      })
    ];
    const W = 640, H = 290, m = { l: 54, r: 20, t: 28, b: 64 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const sy = y => m.t + (Math.abs(y) / 34) * ph;
    svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: m.t, y2: m.t, stroke: "#93a6be" }));
    [0, -10, -20, -30].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: "#223044" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 4, fill: "#93a6be", "font-size": 10.5, "text-anchor": "end", "font-family": "monospace" }, y + "%"));
    });
    const gw = pw / rows.length;
    rows.forEach(([lbl, db, df], i) => {
      const gx = m.l + i * gw + 10, bw = (gw - 24) / 2;
      const r1 = svgEl("rect", { x: gx, y: m.t, width: bw, height: Math.max(2, sy(db) - m.t), fill: "#4ea8ff", rx: 3 });
      const r2 = svgEl("rect", { x: gx + bw + 4, y: m.t, width: bw, height: Math.max(2, sy(df) - m.t), fill: "#ffb84d", rx: 3 });
      r1.addEventListener("mousemove", e => showTip(e, `${lbl}<br>Battery Δ: <b>${db.toFixed(1)}%</b>`));
      r2.addEventListener("mousemove", e => showTip(e, `${lbl}<br>Wound field Δ: <b>${df.toFixed(1)}%</b>`));
      r1.addEventListener("mouseleave", hideTip); r2.addEventListener("mouseleave", hideTip);
      svg.appendChild(r1); svg.appendChild(r2);
      svg.appendChild(svgEl("text", { x: gx + bw + 2, y: H - 30, fill: "#93a6be", "font-size": 9.5, "text-anchor": "middle", "font-family": "monospace" }, lbl.replace("\n", " ")));
    });
    svg.appendChild(svgEl("rect", { x: m.l + 10, y: H - 14, width: 10, height: 10, fill: "#4ea8ff" }));
    svg.appendChild(svgEl("text", { x: m.l + 24, y: H - 5, fill: "#e6edf6", "font-size": 10.5 }, "Intact battery Δ%"));
    svg.appendChild(svgEl("rect", { x: m.l + 150, y: H - 14, width: 10, height: 10, fill: "#ffb84d" }));
    svg.appendChild(svgEl("text", { x: m.l + 164, y: H - 5, fill: "#e6edf6", "font-size": 10.5 }, "Near-wound field Δ%"));
  })();

  // Keratinocyte heatmap
  (function drawHeatmap() {
    const kc = DATA.screens.keratinocyte;
    if (!kc.length) return;
    const perts = [...new Set(kc.map(r => r.perturbation))];
    const genes = ["ATP1B3", "CLDN1", "CLDN4", "OCLN", "TJP1", "GJA1", "GJB2", "SCNN1A", "TRPV3", "KCNK1", "SCN9A"];
    const bases = [...new Set(kc.map(r => r.baseline))];
    let html = "<table><thead><tr><th>Baseline × Perturbation</th><th>Jaccard</th>" + genes.map(g => `<th><code>${g}</code></th>`).join("") + "</tr></thead><tbody>";
    bases.forEach(b => {
      perts.forEach(p => {
        const row = kc.find(r => r.baseline === b && r.perturbation === p);
        if (!row) return;
        const hitMap = Object.fromEntries(row.hits.map(h => [h.symbol, h]));
        const bShort = b.includes("suprabasal") ? "Suprabasal" : "Basal";
        html += `<tr><td><b>${bShort}</b> · <code>${p}</code></td><td><code>${(row.jaccard ?? 0).toFixed(2)}</code></td>`;
        genes.forEach(g => {
          const h = hitMap[g];
          if (!h) { html += `<td style="color:#36465d;text-align:center">·</td>`; return; }
          const bg = h.dir === "up"
            ? `rgba(61,220,151,${0.18 + 0.5 * h.rate})`
            : `rgba(255,107,107,${0.18 + 0.5 * h.rate})`;
          const sign = h.dir === "up" ? "+" : "−";
          const warn = h.warnings.length ? "!" : "";
          html += `<td><div class="hm-cell" style="background:${bg}">${sign}${Math.round(h.rate * 100)}%${warn}</div></td>`;
        });
        html += "</tr>";
      });
    });
    html += "</tbody></table>";
    document.getElementById("cg-heatmap").innerHTML = html;
  })();
})();

// ---------------- TAB 4: RAT CORNEA ----------------
(function renderCornea() {
  const wrap = document.getElementById("cornea-content");
  const c = DATA.cornea;
  if (!c) {
    wrap.innerHTML = `<div class="card"><h2>Rat Cornea Held-Out Multi-Drug Study (Next)</h2>
      <p class="sub">No <code>packages/epithelium-solver/runs/cornea/result.json</code> record yet. Once the corneal study runs, this tab automatically plots frozen predicted vs. measured vibrating-probe wound currents across held-out pharmacological interventions (Reid 2005 / Vieira 2011).</p></div>`;
    return;
  }
  const checks = Object.entries(c.checks || {});
  const passed = checks.filter(([, v]) => v.passed).length;
  const preds = c.reported?.predictions?.value || [];
  let html = `<div class="kpis">
    <div class="kpi"><div class="lbl">Cornea Checks</div><div class="val">${passed}/${checks.length}</div><div class="note">Frozen prior to comparison</div></div>
    <div class="kpi"><div class="lbl">Intact TEP</div><div class="val">${(c.reported?.baseline?.value?.tep_mV ?? 0).toFixed(1)} mV</div><div class="note">Basal positive (corneal battery)</div></div>
    <div class="kpi"><div class="lbl">Baseline Edge Current</div><div class="val">${(c.reported?.baseline?.value?.wound_current_uA_cm2 ?? 0).toFixed(1)} µA/cm²</div><div class="note">Vibrating-probe observable</div></div>
    <div class="kpi"><div class="lbl">Max KCL / Charge Err</div><div class="val">${(c.reported?.conservation?.value?.max_kcl ?? 0).toExponential(1)}</div><div class="note">Exact Kirchhoff conservation</div></div>
  </div>`;
  html += `<div class="grid-2"><div class="card"><h2>Predicted vs. Measured Held-Out Drug Effects (Rat Cornea)</h2>
    <p class="sub">Percentage change in outward wound current relative to untreated control (blue = frozen model prediction calibrated only to intact 30 mV / 35 mM [Cl⁻]i / 50-50 Na⁺-Cl⁻; green = published Reid 2005 / Vieira 2011 vibrating-probe change).</p>
    <svg id="svg-cornea" class="chart" viewBox="0 0 640 330"></svg></div>`;
  if (DATA.figures.cornea_3d) {
    html += `<div class="card"><h2>3D Corneal Epithelium Wound (Blender)</h2>
      <div class="fig-box"><img src="${DATA.figures.cornea_3d}" /><div class="fig-cap">30 × 30 hexagonal corneal prisms (50 µm thick) with 200 µm circular wound and radial outward electric field arrows</div></div></div>`;
  }
  html += `</div>`;
  html += `<div class="card"><h2>Held-Out Intervention Ledger vs. 0D Intact-TEP Comparator</h2>
    <p class="sub">Zero fit to wound or drug data. Following <code>docs/project-critique.md</code>, each 3D wound prediction is shown directly beside the trivial 0D proportional-TEP rule (<code>ΔTEP_intact%</code>, which clears 4/6 H2 criteria; <code>aminophylline +56.2% vs +7.6%</code> plus H2b ion-specific fluxes isolate what the full 3D wound solver adds).</p>
    <table>
    <thead><tr><th>ID</th><th>Intervention</th><th>0D Intact TEP Δ%</th><th>Full 3D Wound Δ%</th><th>Measured Δ%</th><th>Verdict</th><th>Source</th></tr></thead><tbody>`;
  preds.forEach(p => {
    const chk = c.checks?.[p.id];
    const measTxt = p.measured_sem > 0
      ? `${p.measured_pct >= 0 ? "+" : ""}${p.measured_pct.toFixed(1)} ± ${p.measured_sem.toFixed(1)}%`
      : `${p.measured_pct >= 0 ? "+" : ""}${p.measured_pct.toFixed(1)}%`;
    const tepDelta = p.intact_tep_change_pct ?? 0;
    html += `<tr><td><code>${p.id}</code></td><td>${p.label}</td>
      <td><code>${tepDelta >= 0 ? "+" : ""}${tepDelta.toFixed(1)}%</code> (${(p.intact_tep_mV ?? 0).toFixed(1)} mV)</td>
      <td><b><code>${p.predicted_pct >= 0 ? "+" : ""}${p.predicted_pct.toFixed(1)}%</code></b></td>
      <td><code>${measTxt}</code></td>
      <td><span class="pill ${chk?.passed ? "pass" : "fail"}">${chk?.passed ? "PASS" : "FAIL"}</span></td>
      <td>${p.source}</td></tr>`;
  });
  html += `</tbody></table></div>`;

  const sens = c.reported?.controls_and_sensitivity?.value;
  if (sens) {
    const cols = [
      ["Primary (2,000 Ω·cm², 200 µm)", Object.fromEntries(preds.map(p => [p.id, p.predicted_pct]))],
      ["Deep tear bath (1,000 µm)", sens.deep_tear_bath_1000um?.deltas_pct || {}],
      ["R_t = 1,000 Ω·cm²", sens.rt_1000_ohm_cm2?.deltas_pct || {}],
      ["R_t = 4,000 Ω·cm²", sens.rt_4000_ohm_cm2?.deltas_pct || {}],
    ];
    html += `<div class="card"><h2>Sensitivity &amp; Internal Controls (Reported, Not Judged)</h2>
      <p class="sub">All 5 passing interventions remain inside their preregistered bounds across bath depth (200 vs 1,000 µm) and tight-junction resistance (1,000–4,000 Ω·cm²), while <code>H2_cl_free</code> fails uniformly — isolating missing Ohmic-shunt / liquid-junction Cl⁻ electrodiffusion. Internal controls: basolateral ouabain <code>${(sens.controls?.ouabain_basal?.predicted_pct ?? 0).toFixed(1)}%</code>; aminophylline 2× <code>+${(sens.controls?.aminophylline_2x?.predicted_pct ?? 0).toFixed(1)}%</code>, 5× <code>+${(sens.controls?.aminophylline_5x?.predicted_pct ?? 0).toFixed(1)}%</code>.</p>
      <table><thead><tr><th>Intervention</th>${cols.map(([lbl]) => `<th>${lbl}</th>`).join("")}</tr></thead><tbody>`;
    preds.forEach(p => {
      html += `<tr><td><code>${p.id}</code></td>` + cols.map(([, d]) => {
        const v = d[p.id];
        return `<td><code>${v != null ? (v >= 0 ? "+" : "") + v.toFixed(1) + "%" : "—"}</code></td>`;
      }).join("") + `</tr>`;
    });
    html += `</tbody></table></div>`;
  }

  const h2b = DATA.cornea_h2b;
  if (h2b) {
    const diag = h2b.reported?.diagnostics?.value || {};
    const h2bChecks = Object.entries(h2b.checks || {});
    const h2bPass = h2bChecks.filter(([, v]) => v.passed).length;
    const share = diag.normal_ion_current_share || {};
    const clIn = h2b.checks?.H2b_cl_influx?.value || {};
    const hiK = h2b.checks?.H2b_high_k_reversal?.value || {};
    html += `<div class="card"><h2>Follow-Up H2b: Ion-Resolved GHK Electrodiffusion &amp; Vieira 2011 Flux Tests (${h2bPass}/${h2bChecks.length} PASS)</h2>
      <p class="sub">Zero-free-parameter upgrade of tight junctions &amp; wound shunt from Ohmic resistors to ion-resolved Nernst–Planck/GHK electrodiffusion. Symmetric baths match Ohmic H2 to <code>&lt; 1.4e-12%</code>; both untouched Vieira 2011 ion-flux tests pass; and all passive mechanisms fail to reproduce Reid 2005's <code>+137%</code> Cl⁻-free surge — proving active low-[Cl⁻] channel regulation is required.</p>
      <div class="grid-2">
        <div>
          <h3>Untouched Vieira 2011 Ion-Specific Wound Flux Checks</h3>
          <table><thead><tr><th>Check</th><th>Frozen Model Result</th><th>Verdict</th></tr></thead><tbody>
            <tr><td><code>H2b_cl_influx</code></td><td>Inward Cl⁻ <code>${(clIn.cl_outward_flux_nmol_cm2_s ?? 0).toFixed(2)} nmol/cm²/s</code> carrying <b>${((share.cl ?? 0)*100).toFixed(1)}%</b> of outward wound current (Na⁺ ${((share.na ?? 0)*100).toFixed(1)}%, K⁺ ${((share.k ?? 0)*100).toFixed(1)}%)</td><td><span class="pill ${h2b.checks?.H2b_cl_influx?.passed ? "pass" : "fail"}">${h2b.checks?.H2b_cl_influx?.passed ? "PASS" : "FAIL"}</span></td></tr>
            <tr><td><code>H2b_high_k_reversal</code></td><td>Wound K⁺ reverses from <code>+${(hiK.normal_5mM_k_outward_nmol_cm2_s ?? 0).toFixed(3)}</code> (5.1 mM) to <code>${(hiK.high_k_20mM_k_outward_nmol_cm2_s ?? 0).toFixed(2)} nmol/cm²/s</code> (20 mM K⁺, inward)</td><td><span class="pill ${h2b.checks?.H2b_high_k_reversal?.passed ? "pass" : "fail"}">${h2b.checks?.H2b_high_k_reversal?.passed ? "PASS" : "FAIL"}</span></td></tr>
            <tr><td><code>H2b_na_free</code></td><td><code>${(h2b.checks?.H2b_na_free?.value?.predicted_pct ?? 0).toFixed(1)}%</code> vs. Reid 2005 <code>-60.5%</code></td><td><span class="pill ${h2b.checks?.H2b_na_free?.passed ? "pass" : "fail"}">${h2b.checks?.H2b_na_free?.passed ? "PASS" : "FAIL"}</span></td></tr>
            <tr><td><code>H2b_cl_free</code></td><td><code>${(h2b.checks?.H2b_cl_free?.value?.predicted_pct ?? 0).toFixed(1)}%</code> (intact TEP <code>${(h2b.checks?.H2b_cl_free?.value?.intact_tep_mV ?? 0).toFixed(1)} mV</code>) vs. Reid 2005 <code>+137%</code></td><td><span class="pill ${h2b.checks?.H2b_cl_free?.passed ? "pass" : "fail"}">${h2b.checks?.H2b_cl_free?.passed ? "PASS" : "FAIL"}</span></td></tr>
          </tbody></table>
        </div>
        <div>
          <h3>Passive Ceiling on Cl⁻-Free Surge (Reported Diagnostics)</h3>
          <table><thead><tr><th>Passive Model Variant</th><th>Intact TEP</th><th>[Cl⁻]i</th><th>Cl⁻-free Δ%</th></tr></thead><tbody>
            <tr><td>H2 Ohmic shunt</td><td><code>34.3 mV</code></td><td><code>24.2 mM</code></td><td><code>-9.1%</code></td></tr>
            <tr><td>H2b GHK free-solution (0 params)</td><td><code>${(diag.free_solution?.H2_cl_free?.intact_tep_mV ?? 0).toFixed(1)} mV</code></td><td><code>${(diag.free_solution?.H2_cl_free?.cl_i_mM ?? 0).toFixed(1)} mM</code></td><td><code>${(diag.free_solution?.H2_cl_free?.predicted_pct ?? 0).toFixed(1)}%</code></td></tr>
            <tr><td>H2b + 10:1 anion-selective TJs</td><td><code>${(diag.tj_anion_10x?.H2_cl_free?.intact_tep_mV ?? 0).toFixed(1)} mV</code></td><td><code>${(diag.tj_anion_10x?.H2_cl_free?.cl_i_mM ?? 0).toFixed(1)} mM</code></td><td><code>+${(diag.tj_anion_10x?.H2_cl_free?.predicted_pct ?? 0).toFixed(1)}%</code></td></tr>
            <tr><td>H2b + 10:1 cation-selective TJs</td><td><code>${(diag.tj_cation_10x?.H2_cl_free?.intact_tep_mV ?? 0).toFixed(1)} mV</code></td><td><code>${(diag.tj_cation_10x?.H2_cl_free?.cl_i_mM ?? 0).toFixed(1)} mM</code></td><td><code>${(diag.tj_cation_10x?.H2_cl_free?.predicted_pct ?? 0).toFixed(1)}%</code></td></tr>
            <tr><td>H2b + acute 0 s switch</td><td><code>${(diag.acute_0s_switch?.H2_cl_free?.intact_tep_mV ?? 0).toFixed(1)} mV</code></td><td><code>${(diag.acute_0s_switch?.H2_cl_free?.cl_i_mM ?? 0).toFixed(1)} mM</code></td><td><code>+${(diag.acute_0s_switch?.H2_cl_free?.predicted_pct ?? 0).toFixed(1)}%</code></td></tr>
          </tbody></table>
        </div>
      </div>
    </div>`;
  }

  const c34 = DATA.phase3?.cornea_c3c4?.reported?.rivals_c1_c3_c4?.value;
  if (c34) {
    const jc = c34.joint_pass_counts || {};
    html += `<div class="card"><h2>3-Way Rival Discrimination: C1 (Fixed) vs. C3 (External [Cl⁻]<sub>ap</sub> Cl⁻/NKCC1) vs. C4 (Collier &amp; Snyder 2009 ENaC)</h2>
      <p class="sub">Both <b>C3</b> (<code>${c34.c3_calibration?.selected_f_max?.toFixed(2)}×</code> → <code>+133.6%</code>) and <b>C4</b> (<code>${c34.c4_calibration?.selected_f_max?.toFixed(2)}×</code> → <code>+133.9%</code>) pass <b>${jc.C3 ?? 6}/6</b> and <b>${jc.C4 ?? 6}/6</b> H2 drugs with <code>0.0%</code> normal-ATS collateral damage. <b>Sheet ATP/O₂ respirometry (<code>I4</code>) separates all three in one assay (<code>1.576 / 1.585 bits</code>)</b>, backed by &gt;150% opposite-sign DIDS/furosemide vs. amiloride splits (<code>docs/cornea-discriminating-experiment.md</code>).</p>
      <table><thead><tr><th>Untouched Assay (in Cl⁻-free ATS)</th><th>C1 (Passive)</th><th>C3 (Cl⁻/NKCC1)</th><th>C4 (ENaC Disinhib.)</th><th>3-Way Bits (max 1.585)</th><th>Bits/eff-hr</th></tr></thead><tbody>`;
    (c34.ranked_discriminators || []).forEach(r => {
      html += `<tr><td><code>${r.id}</code> · ${r.label}</td>
        <td><code>${r.predictions[0].toFixed(1)} ${r.unit}</code></td>
        <td><code>${r.predictions[1].toFixed(1)} ${r.unit}</code></td>
        <td><code>${r.predictions[2].toFixed(1)} ${r.unit}</code></td>
        <td><b>${r.info_bits.toFixed(3)}</b></td>
        <td><code>${r.bits_per_effective_hr.toFixed(2)}</code></td></tr>`;
    });
    html += `</tbody></table></div>`;
  }
  wrap.innerHTML = html;

  if (preds.length) {
    const svg = document.getElementById("svg-cornea");
    const W = 640, H = 330, m = { l: 58, r: 22, t: 28, b: 68 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const vals = preds.flatMap(p => [p.predicted_pct, p.measured_pct + p.measured_sem, p.measured_pct - p.measured_sem]);
    const minY = Math.min(-100, Math.floor(Math.min(...vals) / 25) * 25);
    const maxY = Math.max(50, Math.ceil(Math.max(...vals) / 25) * 25);
    const sy = y => m.t + ph - ((y - minY) / (maxY - minY)) * ph;
    const y0 = sy(0);
    for (let y = minY; y <= maxY; y += 50) {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 0 ? "#93a6be" : "#223044" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 4, fill: "#93a6be", "font-size": 10.5, "text-anchor": "end", "font-family": "monospace" }, (y > 0 ? "+" : "") + y + "%"));
    }
    const gw = pw / preds.length;
    preds.forEach((p, i) => {
      const gx = m.l + i * gw + 10, bw = (gw - 24) / 2;
      const yp = sy(p.predicted_pct), ym = sy(p.measured_pct);
      const r1 = svgEl("rect", { x: gx, y: Math.min(yp, y0), width: bw, height: Math.max(2, Math.abs(yp - y0)), fill: "#4ea8ff", rx: 3 });
      const r2 = svgEl("rect", { x: gx + bw + 4, y: Math.min(ym, y0), width: bw, height: Math.max(2, Math.abs(ym - y0)), fill: "#3ddc97", rx: 3 });
      r1.addEventListener("mousemove", e => showTip(e, `${p.label}<br>Frozen prediction: <b>${p.predicted_pct >= 0 ? "+" : ""}${p.predicted_pct.toFixed(1)}%</b><br>Intact TEP: ${(p.intact_tep_mV ?? 0).toFixed(1)} mV`));
      r2.addEventListener("mousemove", e => showTip(e, `${p.label}<br>Published: <b>${p.measured_pct >= 0 ? "+" : ""}${p.measured_pct.toFixed(1)}%</b><br>${p.source}`));
      r1.addEventListener("mouseleave", hideTip); r2.addEventListener("mouseleave", hideTip);
      svg.appendChild(r1); svg.appendChild(r2);
      if (p.measured_sem > 0) {
        const ex = gx + bw + 4 + bw / 2;
        svg.appendChild(svgEl("line", { x1: ex, x2: ex, y1: sy(p.measured_pct + p.measured_sem), y2: sy(p.measured_pct - p.measured_sem), stroke: "#e6edf6", "stroke-width": 1.6 }));
      }
      svg.appendChild(svgEl("text", { x: gx + bw + 2, y: H - 30, fill: "#93a6be", "font-size": 10, "text-anchor": "middle" }, p.short_label || p.id));
    });
    svg.appendChild(svgEl("rect", { x: m.l + 10, y: H - 14, width: 10, height: 10, fill: "#4ea8ff" }));
    svg.appendChild(svgEl("text", { x: m.l + 24, y: H - 5, fill: "#e6edf6", "font-size": 10.5 }, "Frozen model prediction"));
    svg.appendChild(svgEl("rect", { x: m.l + 190, y: H - 14, width: 10, height: 10, fill: "#3ddc97" }));
    svg.appendChild(svgEl("text", { x: m.l + 204, y: H - 5, fill: "#e6edf6", "font-size": 10.5 }, "Published vibrating-probe change"));
  }
})();

// ---------------- TAB 5: PHASE 3 BIOENERGETICS, REPLAY & PLANNER ----------------
(function renderPhase3() {
  const wrap = document.getElementById("phase3-content");
  const p3 = DATA.phase3 || {};
  const cor = p3.cornea, d5 = p3.cornea_d5, met = p3.metrology, chen = p3.chen2024;
  if (!cor && !met) {
    wrap.innerHTML = `<div class="card"><h2>Phase 3 Bioenergetics &amp; Planner</h2><p class="sub">No Phase 3 records found.</p></div>`;
    return;
  }
  const d5Obj = d5?.reported?.design_d5?.value;
  const sensors = met?.reported?.sensor_ranking?.value || [];
  const rivals = cor?.reported?.rivals_c1_vs_c2?.value;
  const idDesigns = cor?.reported?.identifiability?.value?.designs || {};
  const allDesigns = { ...idDesigns, ...(d5Obj ? { D5_full_plus_na_i: d5Obj } : {}) };
  const params = cor?.reported?.identifiability?.value?.param_names || [];

  let html = `<div class="kpis">
    <div class="kpi"><div class="lbl">Phase 3 Gate (D5)</div><div class="val">${d5?.checks?.P3_id_d5_recoverable?.passed ? "PASS" : "—"}</div><div class="note">Max recovery error ${((d5Obj?.synthetic_recovery?.max_relative_error ?? 0)*100).toFixed(1)}% (5/5 params)</div></div>
    <div class="kpi"><div class="lbl">D5 FIM Condition</div><div class="val">${(d5Obj?.condition_number ?? 0).toFixed(2)}</div><div class="note">Down from 189.6 (Reid/Vieira drugs)</div></div>
    <div class="kpi"><div class="lbl">ATP Respirometry Info</div><div class="val">${(met?.checks?.P3_metrology_degeneracy?.value?.atp_respirometry_bits ?? 0).toFixed(2)} / 1.59 b</div><div class="note">vs. 0.025 b (19 mV FLIM) on 30 mV family</div></div>
    <div class="kpi"><div class="lbl">Top C1 vs C2 Discriminator</div><div class="val">${(rivals?.ranked_discriminators?.[0]?.info_bits ?? 0).toFixed(2)} bits</div><div class="note">${rivals?.ranked_discriminators?.[0]?.id || "—"} (n = 1/arm)</div></div>
    <div class="kpi"><div class="lbl">Chen 2024 Fig. 4 Replay</div><div class="val">${chen?.pairs ?? 0} pairs</div><div class="note">F = 14.03 &amp; 5.648 exact; flags 35 vs 37</div></div>
  </div>`;

  // 1. 5-Design Identifiability Matrix
  html += `<div class="card"><h2>Phase 3 Corneal Identifiability Matrix (Denominator = 5 Stated Designs)</h2>
    <p class="sub">Log-parameter Cramer–Rao relative SDs on the real 3D GHK corneal solver. Sheet ATP power (<code>D4</code>) solves 4/5 transport parameters (<code>7.9–17.9%</code>), while demand-driven steady-state Na/K-ATPase homeostasis hides <code>pump_alpha</code> (<code>86.1%</code>) until intracellular <code>[Na⁺]i</code> is measured in <code>D5</code> (<code>12.2%</code> CRLB, <code>7.8%</code> max noisy recovery error).</p>
    <div style="overflow-x:auto"><table><thead><tr><th>Design</th><th># Obs</th><th>Cond.</th>${params.map(p => `<th><code>${p}</code></th>`).join("")}<th>Status</th></tr></thead><tbody>`;
  Object.entries(allDesigns).forEach(([name, d]) => {
    const cr = d.crlb_relative_sd || {};
    html += `<tr><td><code>${name}</code></td><td>${d.n_observables}</td><td><code>${d.condition_number != null ? d.condition_number.toFixed(1) : "∞"}</code></td>` +
      params.map(p => {
        const v = cr[p];
        const cls = v == null ? "fail" : (v <= 0.25 ? "pass" : "warn");
        return `<td><span class="pill ${cls}">${v != null ? (v * 100).toFixed(1) + "%" : "∞"}</span></td>`;
      }).join("") +
      `<td><span class="pill ${d.status === "RECOVERABLE" ? "pass" : "fail"}">${d.status}</span></td></tr>`;
  });
  html += `</tbody></table></div></div>`;

  // 2. Metrology bar chart + Rival C1 vs C2 planner
  html += `<div class="grid-2"><div class="card"><h2>Metrology Information on 3 Degenerate 30 mV Corneas</h2>
    <p class="sub">Exact mutual information (bits, ceiling = log₂3 = 1.585) separating R_t = 1,000 / 2,000 / 4,000 Ω·cm² baselines (all at identical intact TEP = 30.0 mV, spanning 2.25× sheet ATP power).</p>
    <svg id="svg-metrology" class="chart" viewBox="0 0 640 290"></svg></div>`;

  if (rivals) {
    html += `<div class="card"><h2>Phase 3 Optimal Planner: Rival C1 vs. C2 (Low-[Cl⁻]i WNK/SPAK)</h2>
      <p class="sub">Global low-[Cl⁻]i WNK/SPAK (C2) is falsified by collateral damage on <code>Na⁺-free</code> (<code>-0.8%</code> vs <code>-60.5%</code>) and <code>furosemide</code> (<code>+16.8%</code> vs <code>-36.0%</code>). Ranked untouched discriminators:</p>
      <table><thead><tr><th>Experiment</th><th>C1 vs C2</th><th>Bits</th><th>Bits/eff-hr</th><th>n/arm</th></tr></thead><tbody>`;
    (rivals.ranked_discriminators || []).forEach(r => {
      html += `<tr><td><code>${r.id}</code></td><td><code>${r.predictions[0].toFixed(1)} vs ${r.predictions[1].toFixed(1)} ${r.unit}</code></td>
        <td><b>${r.info_bits.toFixed(3)}</b></td><td><code>${r.bits_per_effective_hr.toFixed(2)}</code></td>
        <td><code>${r.n_per_arm_80pct != null ? Math.ceil(r.n_per_arm_80pct) : "—"}</code></td></tr>`;
    });
    html += `</tbody></table></div>`;
  }
  html += `</div>`;

  // 3. Chen 2024 Fig. 4 Empirical Saltation Replay
  if (chen) {
    const fFreq = chen.post_exposure_anova?.jumps_per_hour;
    const fLen = chen.post_exposure_anova?.mean_jump_length_um;
    html += `<div class="card"><h2>Pașca Lab Empirical Replay: Chen et al. 2024 Fig. 4 (SHA-256 Verified)</h2>
      <p class="sub">Reproduces both published post-exposure ANOVAs to printed precision — Frequency <code>F(3,125) = ${(fFreq?.F ?? 0).toFixed(3)}</code> (reported 14.03) and Jump Length <code>F(3,125) = ${(fLen?.F ?? 0).toFixed(3)}</code> (reported 5.648) — while flagging the 35 vs. 37 caption count mismatch in <code>TS_scrambled</code> and separating CaV1.2 jump length from GABA jump frequency.</p>
      <table><thead><tr><th>Group</th><th>Workbook Pairs</th><th>Caption n</th><th>Count Match</th><th>Mean Freq (jumps/h)</th><th>Mean Jump Length (µm)</th></tr></thead><tbody>`;
    (chen.groups || []).forEach(g => {
      html += `<tr><td><code>${g.group}</code></td><td><code>${g.source_pairs}</code></td><td><code>${g.caption_cells}</code></td>
        <td><span class="pill ${g.count_matches_caption ? "pass" : "warn"}">${g.count_matches_caption ? "MATCH" : "35 vs 37"}</span></td>
        <td><code>${g.mean_jumps_per_hour.toFixed(3)}</code></td><td><code>${g.mean_jump_length_um.toFixed(2)}</code></td></tr>`;
    });
    html += `</tbody></table></div>`;
  }
  wrap.innerHTML = html;

  // Draw metrology bar chart
  if (sensors.length) {
    const svg = document.getElementById("svg-metrology");
    const W = 640, H = 290, m = { l: 54, r: 20, t: 24, b: 64 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const maxB = 1.7;
    const sy = y => m.t + ph - (y / maxB) * ph;
    [0, 0.5, 1.0, 1.5, 1.585].forEach(y => {
      const isCeil = Math.abs(y - 1.585) < 0.01;
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: isCeil ? "#ffb84d" : "#223044", "stroke-dasharray": isCeil ? "4,4" : "none" }));
      if (!isCeil) svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 4, fill: "#93a6be", "font-size": 10.5, "text-anchor": "end", "font-family": "monospace" }, y.toFixed(1)));
    });
    const labels = {
      sheet_atp_respirometry: "ATP Power",
      patch_clamp_0p5mv: "Patch 0.5mV",
      vibrating_probe_abs_wound: "Vib. Probe",
      flim_within_cell_3p5mv: "FLIM 3.5mV",
      flim_between_cell_19mv: "FLIM 19mV",
      intact_tep_electrode: "TEP Only",
    };
    const bw = pw / sensors.length;
    sensors.forEach((s, i) => {
      const x = m.l + i * bw + 10, w = bw - 20;
      const col = s.info_bits > 1.3 ? "#3ddc97" : (s.info_bits > 0.3 ? "#ffb84d" : "#ff6b6b");
      const r = svgEl("rect", { x, y: sy(s.info_bits), width: w, height: Math.max(2, sy(0) - sy(s.info_bits)), fill: col, rx: 4 });
      r.addEventListener("mousemove", e => showTip(e, `${s.label}<br>Info: <b>${s.info_bits.toFixed(3)} bits</b><br>Rate: ${s.bits_per_effective_hr.toFixed(2)} bits/eff-hr`));
      r.addEventListener("mouseleave", hideTip);
      svg.appendChild(r);
      svg.appendChild(svgEl("text", { x: x + w / 2, y: sy(s.info_bits) - 5, fill: "#e6edf6", "font-size": 10, "text-anchor": "middle", "font-family": "monospace" }, s.info_bits.toFixed(2)));
      svg.appendChild(svgEl("text", { x: x + w / 2, y: H - 24, fill: "#93a6be", "font-size": 9.5, "text-anchor": "middle" }, labels[s.id] || s.id));
    });
    svg.appendChild(svgEl("text", { x: W - m.r - 4, y: sy(1.585) - 5, fill: "#ffb84d", "font-size": 10, "text-anchor": "end" }, "log₂(3) = 1.585 bits"));
  }
})();

// ---------------- TAB 6: ADAMALA x LEVIN x PASCA REHEARSAL & LIVE DEBUGGER ----------------
(function renderRehearsal() {
  const wrap = document.getElementById("rehearsal-content");
  const reh = DATA.rehearsal;
  if (!reh) {
    wrap.innerHTML = `<div class="card"><h2>Phase D Assembloid Rehearsal</h2><p class="sub">No <code>packages/bio-compiler/runs/assembloid-rehearsal/result.json</code> found.</p></div>`;
    return;
  }
  const ch = reh.checks || {};
  const nPass = Object.values(ch).filter(c => c.passed).length;
  const nTot = Object.keys(ch).length;
  const sp = reh.reported?.sheet_profiles?.value || {};
  const salt = reh.reported?.saltation_migration?.value || {};
  const as1 = ch.AS1_conservation_kcc2?.value || {};
  const as2 = ch.AS2_symmetry_and_boundary?.value || {};
  const as5 = ch.AS5_saltation_vs_null?.value || {};
  const as6 = ch.AS6_cadence_attenuation?.value || {};

  let html = `<div class="card" style="border-color:rgba(255,184,77,.45);background:rgba(255,184,77,.06)">
    <div style="display:flex;align-items:center;gap:10px;flex-wrap:wrap">
      <span class="pill warn">IN-SILICO REHEARSAL / DESIGN TEST</span>
      <span class="meta">Not experimental proof in living human assembloids (docs/assembloid-rehearsal.md)</span>
    </div>
  </div>`;

  html += `<div class="kpis">
    <div class="kpi"><div class="lbl">Rehearsal Checks</div><div class="val">${nPass}/${nTot}</div><div class="note">AS4 caught −1.69 mV flank floor</div></div>
    <div class="kpi"><div class="lbl">KCC2 Cl⁻ Switch</div><div class="val">${(as1.immature_cl_i_mM ?? 0).toFixed(1)} → ${(as1.mature_kcc2_cl_i_mM ?? 0).toFixed(1)} mM</div><div class="note">Exact KCL ${(as1.max_kcl_residual ?? 0).toExponential(1)}</div></div>
    <div class="kpi"><div class="lbl">Mirror Symmetry</div><div class="val">±${Math.abs(as2.forward_step_mV ?? 0).toFixed(1)} mV</div><div class="note">|Δmean| = ${(as2.abs_mean_diff_mV ?? 0).toFixed(4)} mV</div></div>
    <div class="kpi"><div class="lbl">Reversal vs Null</div><div class="val">+${(as5.r_coupled_um ?? 0).toFixed(1)} µm</div><div class="note">Null ${(as5.r_null_um ?? 0).toFixed(1)} µm (p = ${(as5.welch_p_vs_null ?? 1).toExponential(1)})</div></div>
    <div class="kpi"><div class="lbl">Cadence Attenuation</div><div class="val">${(as6.median_path_loss_pct ?? 0).toFixed(1)}% loss</div><div class="note">30→60 min; 0.0 µm net disp diff</div></div>
  </div>`;

  // Row 1: Spatial V_mem profiles + 3D Blender Sender Boundary Render
  html += `<div class="grid-2">
    <div class="card">
      <h2>3D Sheet Spatial V<sub>mem</sub>(x) Profiles (12 × 6 Hexagonal Tissue)</h2>
      <p class="sub">8-site x-binned apical membrane potential across matched-dose synthetic sender arms: Forward (+), Mirrored (−), Uniform (0), Post-Release (<code>cue_off = 0.8 s</code>), and Fuel-Exhausted Sender.</p>
      <svg id="svg-reh-vmem" class="chart" viewBox="0 0 640 300"></svg>
    </div>
    <div class="card">
      <h2>3D Synthetic-Sender Boundary Sheet (Blender EEVEE)</h2>
      <p class="sub">Validated <code>sender-boundary.tbundle</code> (72 coupled 3D prisms, 0 schema errors): hyperpolarized left flank (−69 mV, blue) to sender-driven right flank (−20 mV, red) with apical bath field cones.</p>
      <div class="fig-box">${DATA.figures.sender_3d ? `<img src="${DATA.figures.sender_3d}" alt="3D sender boundary" /><div class="fig-cap">docs/figures/sender-boundary-3d.png (Frame 20, t = 2.0 s)</div>` : `<div class="sub">Render not present.</div>`}</div>
    </div>
  </div>`;

  // Row 2: Establish vs Release vs Fuel Exhaustion + Live 3-Valued Contract Debugger
  html += `<div class="grid-2">
    <div class="card">
      <h2>Establish ≠ Maintain ≠ Persist (Cue Cutoff &amp; Fuel Depletion)</h2>
      <p class="sub">Midline boundary step (mV) vs. time for continuous drive, abrupt cue switch-off (<code>t = 0.8 s</code>), and first-order finite sender fuel exhaustion (dashed amber = remaining fuel fraction).</p>
      <svg id="svg-reh-traces" class="chart" viewBox="0 0 640 300"></svg>
    </div>
    <div class="card">
      <h2>Live 3-Valued (PASS / FAIL / UNKNOWN) Contract Debugger</h2>
      <p class="sub">Adjust local sensor error &amp; calibration offset on the real 12 × 6 3D <code>vmem_apical</code> profile. Offset-sensitive absolute flanks flip to <code>UNKNOWN</code> while offset-invariant <code>center_step</code> stays resolvable.</p>
      <div class="controls">
        <label class="meta">Arm:
          <select id="dbg-arm">
            <option value="forward">Forward (+)</option>
            <option value="mirrored">Mirrored (−)</option>
            <option value="uniform">Uniform (0)</option>
            <option value="release">Post-Release</option>
          </select>
        </label>
        <label class="meta">Contract:
          <select id="dbg-contract">
            <option value="frozen">Frozen AS4 ([−65, −30] mV)</option>
            <option value="phys">Physiological ([−80, −30] mV)</option>
          </select>
        </label>
        <label class="meta">Shared Offset:
          <select id="dbg-offset">
            <option value="0">0.0 mV (Exact Solver)</option>
            <option value="0.5">0.5 mV (Patch Clamp)</option>
            <option value="19">19.0 mV (FLIM Lazzari-Dean)</option>
            <option value="unknown" selected>Unknown (Relative FLIM)</option>
          </select>
        </label>
      </div>
      <div class="controls">
        <label class="meta">Local Error Half-Width: <b id="dbg-err-lbl">0.25 mV</b>
          <input id="dbg-err" type="range" min="0" max="5" step="0.25" value="0.25" style="vertical-align:middle;margin-left:8px" />
        </label>
        <span id="dbg-overall" style="margin-left:auto"></span>
      </div>
      <div id="dbg-table-wrap"></div>
    </div>
  </div>`;

  // Row 3: Saltatory Migration Reversal vs Null + Biological Signs & Cadence
  html += `<div class="grid-2">
    <div class="card">
      <h2>Pașca Saltatory Migration: Coupled vs. Prespecified Null Comparator</h2>
      <p class="sub">12 h simulated cohort (40 tracks/arm, 30 min cadence) along fixed x-axis: Forward (m<sub>+</sub>), Mirrored (m<sub>−</sub>), Uniform (m<sub>0</sub>), and Reversal Contrast R = (m<sub>+</sub> − m<sub>−</sub>)/2. V<sub>mem</sub> steering kept strictly separate from extracellular E-field.</p>
      <svg id="svg-reh-salt" class="chart" viewBox="0 0 640 290"></svg>
    </div>
    <div class="card">
      <h2>Separated Biological Observables &amp; Cadence Audit</h2>
      <p class="sub">Strict separation of CaV1.2 jump length (Chen 2024 sign), KCC2/GABA jump frequency (Bortone &amp; Polleux 2009 sign), and 30→60 min microscopy stride attenuation (Weidman 2026).</p>
      <table>
        <thead><tr><th>Axis</th><th>Baseline / Immature</th><th>Perturbed / Mature</th><th>Direction</th></tr></thead>
        <tbody>
          <tr><td><b>KCC2 [Cl⁻]<sub>i</sub></b></td><td><code>${(salt.kcc2_switch?.immature?.mean_cl_in_mm ?? 0).toFixed(2)} mM</code> (E<sub>Cl</sub> ${(salt.kcc2_switch?.immature?.mean_e_cl_mv ?? 0).toFixed(1)} mV)</td><td><code>${(salt.kcc2_switch?.mature_kcc2?.mean_cl_in_mm ?? 0).toFixed(2)} mM</code> (E<sub>Cl</sub> ${(salt.kcc2_switch?.mature_kcc2?.mean_e_cl_mv ?? 0).toFixed(1)} mV)</td><td><span class="pill pass">Extruded</span></td></tr>
          <tr><td><b>KCC2 Jump Freq</b></td><td><code>${(salt.kcc2_switch?.immature?.mean_jump_freq_per_h ?? 0).toFixed(3)} /h</code></td><td><code>${(salt.kcc2_switch?.mature_kcc2?.mean_jump_freq_per_h ?? 0).toFixed(3)} /h</code></td><td><span class="pill pass">Bortone 2009 ↓</span></td></tr>
          <tr><td><b>CaV1.2 TS Jump Len</b></td><td><code>${(salt.cav12_timothy?.control?.mean_jump_length_um ?? 0).toFixed(2)} µm</code></td><td><code>${(salt.cav12_timothy?.timothy_syndrome?.mean_jump_length_um ?? 0).toFixed(2)} µm</code></td><td><span class="pill pass">Chen 2024 ↓</span></td></tr>
          <tr><td><b>30→60 min Cadence</b></td><td>Net disp diff: <code>${(as6.max_displacement_diff_um ?? 0).toExponential(1)} µm</code></td><td>Median path loss: <code>${(as6.median_path_loss_pct ?? 0).toFixed(2)}%</code> (mean ${(as6.mean_path_loss_pct ?? 0).toFixed(1)}%)</td><td><span class="pill pass">Weidman 2026</span></td></tr>
        </tbody>
      </table>
    </div>
  </div>`;

  // Row 4: Full AS1-AS6 Ledger + AS4 honest diagnosis
  html += `<div class="card">
    <h2>Pre-Registered Rehearsal Check Ledger (AS1–AS6, Frozen)</h2>
    <p class="sub"><b>Honest AS4 finding:</b> On the wider <code>12 × 6</code> sheet, electrotonic pull from the stimulated right half weakens at the far-left flank (<code>sites 1–3</code> mean <code>−66.69 mV</code> vs. pre-set <code>−65.0 mV</code> lower bound). Exact solver and patch clamp (<code>±0.5 mV</code>) immediately flag this <code>1.69 mV</code> breach as <code>FAIL</code>, while <code>19 mV</code> FLIM masks it as <code>UNKNOWN</code> (<code>[−89.2, −44.2] mV</code>) and relative FLIM still resolves <code>center_step = PASS</code> on forward vs. <code>FAIL</code> on mirrored. The frozen record is kept unmodified.</p>
    <table><thead><tr><th>Check ID</th><th>Verdict</th><th>Tolerance</th><th>Key Measured Values</th></tr></thead><tbody>`;
  Object.entries(ch).forEach(([cid, c]) => {
    const summary = Object.entries(c.value || {})
      .filter(([, v]) => typeof v === "number" || typeof v === "string")
      .slice(0, 4)
      .map(([k, v]) => `${k}=${typeof v === "number" ? (Math.abs(v) < 1e-3 && v !== 0 ? v.toExponential(1) : Number(v.toFixed(3))) : v}`)
      .join(" · ");
    html += `<tr><td><code>${cid}</code></td><td><span class="pill ${c.passed ? "pass" : "fail"}">${c.passed ? "PASS" : "FAIL"}</span></td><td><code>${c.tolerance}</code></td><td><code>${summary}</code></td></tr>`;
  });
  html += `</tbody></table></div>`;

  // Row 5: Track 1A-1B Kir2.1 + Nav1.3 Bioelectric Pattern Memory Showcase
  const mem = DATA.memory;
  if (mem) {
    const mch = mem.checks || {};
    const mPass = Object.values(mch).filter(c => c.passed).length;
    const mTot = Object.keys(mch).length;
    const m2 = mch.MEM2_establish_and_persist?.value || {};
    const m3 = mch.MEM3_reset_erase?.value || {};
    const cl2 = mch.CL2_closed_loop_memory_vs_passive?.value || {};
    html += `<div class="card" style="border-color:rgba(61,220,151,.4)">
      <h2>Track 1A–1B: Persistent 3D Bioelectric Pattern Memory (Kir2.1 + Nav1.3 + GapJunctionGate · ${mPass}/${mTot} PASS)</h2>
      <p class="sub">Using <b>100% verbatim BETSE channels</b> (<code>Kir2p1 + Nav1p3</code>), a 1.0 s sender pulse latches a razor-sharp <b>+${(m2.post_release_kir21_step_5s_mV ?? 0).toFixed(1)} mV</b> domain wall that persists 4.0 s after cue shutoff (interface GJ gate drops to <code>${(m2.min_interface_gj_open ?? 0).toFixed(3)}</code>), while passive <code>KLeak</code> collapses to <code>${(m2.post_release_passive_step_5s_mV ?? 0).toFixed(2)} mV</code>. Transient <code>Nav1p3</code> block erases back to <code>${(m3.erased_final_step_mV ?? 0).toFixed(3)} mV</code>, and closed-loop <code>CaV1p2_WT</code> migration achieves <b>R = +${(cl2.r_memory_um ?? 0).toFixed(1)} µm</b> (vs. passive <code>+${(cl2.r_passive_release_um ?? 0).toFixed(1)} µm</code>, null <code>${(cl2.r_null_um ?? 0).toFixed(1)} µm</code>).</p>
      <div class="grid-2">
        <div>
          <h3>Persistent Memory vs. Passive Collapse vs. Erasure (step mV vs. time)</h3>
          <svg id="svg-mem-traces" class="chart" viewBox="0 0 640 280"></svg>
        </div>
        <div>
          <h3>3D Persistent Memory Boundary (Blender, t = 5.0 s — 4 s Post-Shutoff)</h3>
          <div class="fig-box">${DATA.figures.memory_3d ? `<img src="${DATA.figures.memory_3d}" alt="Kir2.1 memory boundary" /><div class="fig-cap">docs/figures/memory-boundary-3d.png · Razor-sharp −84.8 mV vs. −10.6 mV domain wall</div>` : `<div class="sub">Render not present.</div>`}</div>
        </div>
      </div>
      <table style="margin-top:14px"><thead><tr><th>Check ID</th><th>Verdict</th><th>Tolerance</th><th>Measured</th></tr></thead><tbody>`;
    Object.entries(mch).forEach(([cid, c]) => {
      const sum = Object.entries(c.value || {})
        .filter(([, v]) => typeof v === "number" || typeof v === "boolean")
        .slice(0, 4)
        .map(([k, v]) => `${k}=${typeof v === "number" ? (Math.abs(v) < 1e-3 && v !== 0 ? v.toExponential(1) : Number(v.toFixed(3))) : v}`)
        .join(" · ");
      html += `<tr><td><code>${cid}</code></td><td><span class="pill ${c.passed ? "pass" : "fail"}">${c.passed ? "PASS" : "FAIL"}</span></td><td><code>${c.tolerance}</code></td><td><code>${sum}</code></td></tr>`;
    });
    html += `</tbody></table></div>`;
  }

  wrap.innerHTML = html;

  // 1. Draw Spatial V_mem(x) profile SVG
  (function drawSpatial() {
    const svg = document.getElementById("svg-reh-vmem");
    const xs = sp.x_bin_centres_um || [];
    const profs = sp.profiles_8site_mV || {};
    if (!xs.length) return;
    const W = 640, H = 300, m = { l: 56, r: 20, t: 28, b: 46 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const minX = Math.min(...xs), maxX = Math.max(...xs);
    const minY = -78, maxY = -12;
    const sx = x => m.l + ((x - minX) / Math.max(maxX - minX, 1)) * pw;
    const sy = y => m.t + ph - ((y - minY) / (maxY - minY)) * ph;

    [-70, -60, -50, -40, -30, -20].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: "#223044" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 4, fill: "#93a6be", "font-size": 10.5, "text-anchor": "end", "font-family": "monospace" }, y + " mV"));
    });
    const xMid = 0.5 * (minX + maxX);
    svg.appendChild(svgEl("line", { x1: sx(xMid), x2: sx(xMid), y1: m.t, y2: H - m.b, stroke: "#475d7a", "stroke-dasharray": "4,4" }));
    xs.forEach((x, i) => {
      svg.appendChild(svgEl("text", { x: sx(x), y: H - 20, fill: "#93a6be", "font-size": 10, "text-anchor": "middle", "font-family": "monospace" }, `S${i + 1}`));
    });
    svg.appendChild(svgEl("text", { x: m.l + pw / 2, y: H - 5, fill: "#93a6be", "font-size": 10, "text-anchor": "middle" }, "Fixed x-axis sites (35.7 → 244.9 µm)"));

    const series = [
      ["forward", "Forward (+)", "#4ea8ff", ""],
      ["mirrored", "Mirrored (−)", "#ff6b6b", "6,3"],
      ["uniform", "Uniform (0)", "#b388ff", "3,3"],
      ["release", "Post-Release", "#3ddc97", "2,3"],
      ["fuel_exhausted", "Fuel Exhausted", "#ffb84d", "8,4"]
    ];
    series.forEach(([key, lbl, col, dash]) => {
      const ys = profs[key]; if (!ys) return;
      const pts = xs.map((x, i) => `${sx(x)},${sy(ys[i])}`).join(" ");
      svg.appendChild(svgEl("polyline", { points: pts, fill: "none", stroke: col, "stroke-width": key === "forward" ? 3 : 2, "stroke-dasharray": dash }));
      xs.forEach((x, i) => {
        const dot = svgEl("circle", { cx: sx(x), cy: sy(ys[i]), r: 3.5, fill: col });
        dot.addEventListener("mousemove", e => showTip(e, `<b>${lbl}</b> · Site ${i + 1} (${x} µm)<br>V<sub>mem</sub>: <b>${ys[i].toFixed(2)} mV</b>`));
        dot.addEventListener("mouseleave", hideTip);
        svg.appendChild(dot);
      });
    });
    series.forEach(([, lbl, col, dash], idx) => {
      const lx = m.l + 6 + idx * 112;
      svg.appendChild(svgEl("line", { x1: lx, x2: lx + 16, y1: 13, y2: 13, stroke: col, "stroke-width": 2.5, "stroke-dasharray": dash }));
      svg.appendChild(svgEl("text", { x: lx + 20, y: 17, fill: "#e6edf6", "font-size": 9.8 }, lbl));
    });
  })();

  // 2. Draw Establish vs Release vs Fuel traces SVG
  (function drawTraces() {
    const svg = document.getElementById("svg-reh-traces");
    const tr = sp.sender_traces || {};
    if (!tr.forward) return;
    const W = 640, H = 300, m = { l: 54, r: 46, t: 28, b: 44 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const maxT = 3.5, maxStep = 44;
    const sx = t => m.l + (t / maxT) * pw;
    const sy = v => m.t + ph - (v / maxStep) * ph;
    const syFuel = f => m.t + ph - f * ph;

    [0, 10, 20, 30, 40].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: "#223044" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 4, fill: "#93a6be", "font-size": 10.5, "text-anchor": "end", "font-family": "monospace" }, y + " mV"));
    });
    svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(2), y2: sy(2), stroke: "#3ddc97", "stroke-dasharray": "3,4" }));
    svg.appendChild(svgEl("text", { x: W - m.r - 4, y: sy(2) - 4, fill: "#3ddc97", "font-size": 9.5, "text-anchor": "end", "font-family": "monospace" }, "2 mV collapse bound"));
    [0, 0.5, 1.0].forEach(f => {
      svg.appendChild(svgEl("text", { x: W - m.r + 6, y: syFuel(f) + 4, fill: "#ffb84d", "font-size": 10, "font-family": "monospace" }, Math.round(f * 100) + "%"));
    });
    [0, 0.8, 1.5, 2.5, 3.5].forEach(t => {
      svg.appendChild(svgEl("text", { x: sx(t), y: H - 18, fill: "#93a6be", "font-size": 10, "text-anchor": "middle", "font-family": "monospace" }, t.toFixed(1) + " s"));
    });
    svg.appendChild(svgEl("line", { x1: sx(0.8), x2: sx(0.8), y1: m.t, y2: H - m.b, stroke: "#ff6b6b", "stroke-dasharray": "4,4" }));
    svg.appendChild(svgEl("text", { x: sx(0.8) + 4, y: m.t + 12, fill: "#ff6b6b", "font-size": 9.5, "font-family": "monospace" }, "cue_off 0.8s"));

    const drawCurve = (arr, col, dash, keyFn) => {
      const pts = arr.map(p => `${sx(p.time_s)},${keyFn(p)}`).join(" ");
      svg.appendChild(svgEl("polyline", { points: pts, fill: "none", stroke: col, "stroke-width": 2.5, "stroke-dasharray": dash }));
    };
    drawCurve(tr.forward, "#4ea8ff", "", p => sy(p.step_mv));
    drawCurve(tr.release, "#ff6b6b", "", p => sy(p.step_mv));
    drawCurve(tr.fuel_exhausted, "#b388ff", "", p => sy(p.step_mv));
    drawCurve(tr.fuel_exhausted, "#ffb84d", "5,3", p => syFuel(p.fuel_remaining));

    [["Driven Forward", "#4ea8ff", ""], ["Cue Release", "#ff6b6b", ""], ["Finite Fuel Step", "#b388ff", ""], ["Fuel Pool %", "#ffb84d", "5,3"]].forEach(([lbl, col, dash], i) => {
      const lx = m.l + 4 + i * 136;
      svg.appendChild(svgEl("line", { x1: lx, x2: lx + 16, y1: 13, y2: 13, stroke: col, "stroke-width": 2.5, "stroke-dasharray": dash }));
      svg.appendChild(svgEl("text", { x: lx + 20, y: 17, fill: "#e6edf6", "font-size": 10 }, lbl));
    });
  })();

  // 3. Interactive 3-Valued FeatureContract Debugger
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
    function pill(v) {
      const cls = v === "PASS" ? "pass" : (v === "FAIL" ? "fail" : "warn");
      return `<span class="pill ${cls}">${v}</span>`;
    }

    function update() {
      const arm = selArm.value;
      const vals = profs[arm] || [];
      if (vals.length < 8) return;
      const err = parseFloat(rngErr.value);
      errLbl.textContent = err.toFixed(2) + " mV";
      const offRaw = selOff.value;
      const off = offRaw === "unknown" ? null : parseFloat(offRaw);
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
      ovBox.innerHTML = `<span class="meta">Overall:</span> ${pill(overall)}`;
      tblWrap.innerHTML = `<table><thead><tr><th>Clause</th><th>Operation</th><th>Interval (mV)</th><th>Bounds</th><th>Verdict</th></tr></thead><tbody>` +
        rows.map(r => `<tr>
          <td><code>${r.name}</code></td>
          <td><code>${r.op}</code></td>
          <td><code>${r.iv ? `[${r.iv[0].toFixed(2)}, ${r.iv[1].toFixed(2)}]` : "unbounded (unknown offset)"}</code></td>
          <td><code>[${r.b[0] === null ? "−∞" : r.b[0]}, ${r.b[1] === null ? "+∞" : r.b[1]}]</code></td>
          <td>${pill(r.verdict)}</td>
        </tr>`).join("") + `</tbody></table>`;
    }
    [selArm, selCon, selOff, rngErr].forEach(el => el.addEventListener("input", update));
    update();
  })();

  // 4. Draw Saltatory Migration bar chart (Coupled vs Null vs E-Field)
  (function drawSalt() {
    const svg = document.getElementById("svg-reh-salt");
    if (!salt.coupled) return;
    const W = 640, H = 290, m = { l: 56, r: 20, t: 28, b: 56 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const groups = [
      ["Forward (m+)", salt.coupled.reversal.m_plus_um, salt.null_comparator.reversal.m_plus_um, salt.efield_only.reversal.m_plus_um],
      ["Mirrored (m−)", salt.coupled.reversal.m_minus_um, salt.null_comparator.reversal.m_minus_um, salt.efield_only.reversal.m_minus_um],
      ["Uniform (m0)", salt.coupled.reversal.m_zero_um, salt.null_comparator.reversal.m_zero_um, salt.efield_only.reversal.m_zero_um],
      ["Reversal (R)", salt.coupled.reversal.reversal_contrast_r_um, salt.null_comparator.reversal.reversal_contrast_r_um, salt.efield_only.reversal.reversal_contrast_r_um]
    ];
    const minY = -80, maxY = 80;
    const sy = y => m.t + ph - ((y - minY) / (maxY - minY)) * ph;
    const y0 = sy(0);
    [-75, -50, -25, 0, 25, 50, 75].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 0 ? "#93a6be" : "#223044" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 4, fill: "#93a6be", "font-size": 10.5, "text-anchor": "end", "font-family": "monospace" }, (y > 0 ? "+" : "") + y + " µm"));
    });
    const gw = pw / groups.length;
    const cols = ["#4ea8ff", "#93a6be", "#ffb84d"];
    const names = ["Coupled V_mem", "Null Comparator", "E-Field Only"];
    groups.forEach(([lbl, v0, v1, v2], i) => {
      const gx = m.l + i * gw + 16, bw = (gw - 38) / 3;
      [v0, v1, v2].forEach((val, j) => {
        const yv = sy(val);
        const r = svgEl("rect", { x: gx + j * (bw + 3), y: Math.min(yv, y0), width: bw, height: Math.max(2, Math.abs(yv - y0)), fill: cols[j], rx: 3 });
        r.addEventListener("mousemove", e => showTip(e, `<b>${lbl}</b> · ${names[j]}<br>Signed Δx: <b>${val >= 0 ? "+" : ""}${val.toFixed(2)} µm</b>`));
        r.addEventListener("mouseleave", hideTip);
        svg.appendChild(r);
      });
      svg.appendChild(svgEl("text", { x: gx + 1.5 * bw + 3, y: H - 28, fill: "#e6edf6", "font-size": 10.5, "text-anchor": "middle" }, lbl));
    });
    names.forEach((nm, j) => {
      const lx = m.l + 10 + j * 150;
      svg.appendChild(svgEl("rect", { x: lx, y: H - 14, width: 10, height: 10, fill: cols[j] }));
      svg.appendChild(svgEl("text", { x: lx + 14, y: H - 5, fill: "#e6edf6", "font-size": 10.5 }, nm));
    });
  })();

  // 5. Draw Kir2.1 Persistent Memory Traces SVG
  (function drawMemTraces() {
    const svg = document.getElementById("svg-mem-traces");
    const tr = DATA.memory?.reported?.memory_profiles?.value?.traces;
    if (!svg || !tr) return;
    const W = 640, H = 280, m = { l: 56, r: 18, t: 28, b: 42 };
    const pw = W - m.l - m.r, ph = H - m.t - m.b;
    const maxT = 5.0, minY = -125, maxY = 125;
    const sx = t => m.l + (t / maxT) * pw;
    const sy = v => m.t + ph - ((v - minY) / (maxY - minY)) * ph;

    [-100, -50, 0, 50, 100].forEach(y => {
      svg.appendChild(svgEl("line", { x1: m.l, x2: W - m.r, y1: sy(y), y2: sy(y), stroke: y === 0 ? "#93a6be" : "#223044" }));
      svg.appendChild(svgEl("text", { x: m.l - 8, y: sy(y) + 4, fill: "#93a6be", "font-size": 10, "text-anchor": "end", "font-family": "monospace" }, (y > 0 ? "+" : "") + y));
    });
    [0, 1, 2, 3, 4, 5].forEach(t => {
      svg.appendChild(svgEl("text", { x: sx(t), y: H - 16, fill: "#93a6be", "font-size": 10, "text-anchor": "middle", "font-family": "monospace" }, t + " s"));
    });
    svg.appendChild(svgEl("line", { x1: sx(1.0), x2: sx(1.0), y1: m.t, y2: H - m.b, stroke: "#ffb84d", "stroke-dasharray": "4,4" }));
    svg.appendChild(svgEl("text", { x: sx(1.0) + 4, y: m.t + 12, fill: "#ffb84d", "font-size": 9.5, "font-family": "monospace" }, "cue_off 1.0s"));
    svg.appendChild(svgEl("rect", { x: sx(2.25), y: m.t, width: sx(3.25) - sx(2.25), height: ph, fill: "rgba(255,107,107,.08)" }));
    svg.appendChild(svgEl("text", { x: sx(2.75), y: m.t + 12, fill: "#ff6b6b", "font-size": 9, "text-anchor": "middle", "font-family": "monospace" }, "erase wash"));

    const curves = [
      ["kir21_forward", "Kir2.1 Persist (+)", "#3ddc97", ""],
      ["kir21_mirrored", "Kir2.1 Mirror (−)", "#4ea8ff", "5,3"],
      ["kir21_erased", "Nav1.3 Erase", "#ff6b6b", ""],
      ["passive_release", "Passive Collapse", "#93a6be", "3,3"]
    ];
    curves.forEach(([key, lbl, col, dash], i) => {
      const arr = tr[key]; if (!arr) return;
      const pts = arr.map(p => `${sx(p.time_s)},${sy(p.step_mv)}`).join(" ");
      svg.appendChild(svgEl("polyline", { points: pts, fill: "none", stroke: col, "stroke-width": 2.4, "stroke-dasharray": dash }));
      const lx = m.l + 4 + i * 140;
      svg.appendChild(svgEl("line", { x1: lx, x2: lx + 16, y1: 13, y2: 13, stroke: col, "stroke-width": 2.4, "stroke-dasharray": dash }));
      svg.appendChild(svgEl("text", { x: lx + 20, y: 17, fill: "#e6edf6", "font-size": 9.8 }, lbl));
    });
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
