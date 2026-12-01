"""CLI for ``cellgemma-adapter``: Phase 0 audit, HPA fetch, screens, and episolver bridge."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import typer

from cellgemma_adapter.audit import DEFAULT_RUNS, PACKAGE_ROOT, run_phase0_audit
from cellgemma_adapter.baselines import (
    DEFAULT_RAW_DIR,
    fetch_hpa_single_cell,
    load_hpa_cell_type,
    panel_visibility,
)
from cellgemma_adapter.bridge import DEFAULT_BASE_CONFIG, TransferSpec, emit_scenarios, run_bridge
from cellgemma_adapter.panel import BIOELECTRIC_PANEL
from cellgemma_adapter.screen import load_screen_config, run_screen

app = typer.Typer(no_args_is_help=True, add_completion=False)
DEFAULT_WORK = PACKAGE_ROOT / "data" / "work"


@app.callback()
def main(verbose: bool = typer.Option(False, "--verbose", "-v")) -> None:
    logging.basicConfig(
        level=logging.INFO if verbose else logging.WARNING,
        format="%(levelname)s %(name)s: %(message)s",
    )


@app.command("fetch-hpa")
def fetch_hpa(
    cache_dir: Path = typer.Option(DEFAULT_RAW_DIR / "hpa", help="Cache directory for HPA zip"),
    overwrite: bool = typer.Option(False, help="Re-download even if cached"),
) -> None:
    """Download Human Protein Atlas single-cell TSV and inspect keratinocyte panel visibility."""
    zip_path = fetch_hpa_single_cell(cache_dir=cache_dir, overwrite=overwrite)
    typer.echo(f"cached {zip_path}")
    for ct in ("Basal keratinocytes", "Suprabasal keratinocytes"):
        prof = load_hpa_cell_type(ct, path=zip_path)
        vis = panel_visibility(prof, BIOELECTRIC_PANEL, top_k=1000)
        typer.echo(
            f"  {prof.name}: {vis['in_source_top_k_count']}/{vis['total_panel_genes']} "
            f"panel genes in top-1000 Source: ({vis['expressed_below_top_k_count']} below 1000, "
            f"{vis['zero_or_absent_count']} zero/absent)"
        )


@app.command()
def audit(
    only: list[str] = typer.Option(None, help="Check IDs, e.g. G1 G2 G3 G5"),
    live: bool = typer.Option(False, help="Download 15.6 GB model weights and run G4/G6 live"),
    offline: bool = typer.Option(False, help="Run completely offline checks (G1, G3, mock G4/G6)"),
    device: str = typer.Option("auto", help="auto, mps, cuda, or cpu"),
    runs_dir: Path = typer.Option(DEFAULT_RUNS, help="Directory for runs/phase0/result.json"),
    max_new_tokens: int = typer.Option(1024, help="Max tokens generated per live draw"),
) -> None:
    """Run Phase 0 CellGemma audit checks (G1-G6) and write runs/phase0/result.json."""
    out = run_phase0_audit(
        only=only,
        live=live,
        offline=offline,
        device=device,
        runs_dir=runs_dir,
        max_new_tokens=max_new_tokens,
    )
    typer.echo(f"wrote {out}")


@app.command()
def screen(
    config: Path = typer.Argument(..., help="Path to YAML ScreenConfig"),
    live: bool = typer.Option(False, help="Run real google/cellgemma-e4b (otherwise MockBackend)"),
    replicates: int | None = typer.Option(None, min=1, help="Override config replicate count"),
    max_new_tokens: int | None = typer.Option(None, min=32, help="Override max_new_tokens"),
    device: str = typer.Option("auto", help="auto, mps, cuda, or cpu"),
    runs_dir: Path = typer.Option(DEFAULT_RUNS, help="Directory for runs/<name>/result.json"),
) -> None:
    """Run a preregistered bioelectric perturbation screen and write result.json + summary.md."""
    cfg = load_screen_config(config)
    updates = {}
    if replicates is not None:
        updates["replicates"] = replicates
    if max_new_tokens is not None:
        updates["max_new_tokens"] = max_new_tokens
    if updates:
        cfg = cfg.model_copy(update=updates)
    out = run_screen(
        cfg,
        config_dir=config.resolve().parent,
        live=live,
        device=device,
        runs_dir=runs_dir,
    )
    typer.echo(f"wrote {out}")
    typer.echo(f"wrote {out.parent / 'summary.md'}")


@app.command("emit-scenarios")
def emit_scenarios_cmd(
    result_json: Path = typer.Argument(..., help="Path to runs/<name>/result.json"),
    out_dir: Path = typer.Option(
        DEFAULT_WORK / "scenarios", help="Output directory for hashed SkinRunConfig YAMLs"
    ),
    base_config: Path = typer.Option(
        DEFAULT_BASE_CONFIG, help="Base episolver skin YAML (default: skin-forearm.yaml)"
    ),
    min_rate: float = typer.Option(0.6, help="Minimum replicate hit fraction"),
    include_unverified: bool = typer.Option(
        False, help="Allow mrna_only / absent_human_epidermis genes (not recommended)"
    ),
    perturbation: list[str] = typer.Option(None, help="Filter to specific perturbation_id(s)"),
) -> None:
    """Emit sensitivity-bracketed, SHA-256-hashed SkinRunConfig YAMLs from a screen result."""
    transfer = TransferSpec(
        min_replicate_rate=min_rate,
        include_unverified_channels=include_unverified,
    )
    manifest = emit_scenarios(
        screen_result_path=result_json,
        out_dir=out_dir,
        base_config_path=base_config,
        transfer=transfer,
        perturbation_filter=perturbation or None,
    )
    data = json.loads(manifest.read_text(encoding="utf-8"))
    typer.echo(
        f"wrote {manifest} ({len(data['scenarios'])} scenarios, {len(data['skipped'])} skipped)"
    )


@app.command("run-bridge")
def run_bridge_cmd(
    manifest: Path = typer.Argument(..., help="Path to scenarios.json emitted by emit-scenarios"),
    tier: str = typer.Option(
        "nominal", help="Sensitivity tier to run (conservative/nominal/strong)"
    ),
    limit: int | None = typer.Option(None, min=1, help="Cap number of scenarios to simulate"),
) -> None:
    """Run static baseline + emitted scenarios through episolver skin-sim via subprocess."""
    report = run_bridge(manifest, tier_filter=tier, limit=limit)
    typer.echo(f"wrote {report}")


if __name__ == "__main__":
    app()
