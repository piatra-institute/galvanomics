"""CLI for ``bio-compiler``: empirical replays, Phase 3 identifiability, and experiment planner."""

from __future__ import annotations

import json
from pathlib import Path

import typer

from biocompiler.empirical import DEFAULT_WORKBENCH_ZIP, replay_chen2024_fig4
from biocompiler.rehearsal import DEFAULT_BUNDLE_OUT, run_assembloid_rehearsal_study
from biocompiler.studies import (
    DEFAULT_RUNS,
    run_phase3_cornea_d5_followup,
    run_phase3_cornea_study,
    run_phase3_metrology_study,
)

app = typer.Typer(no_args_is_help=True, add_completion=False)


@app.command("replay-chen2024")
def replay_chen2024(
    source: Path = typer.Option(
        DEFAULT_WORKBENCH_ZIP,
        help="Path to chen2024_fig4.xlsx or physiology-workbench.zip",
    ),
    out: Path = typer.Option(None, help="Optional JSON output path"),
) -> None:
    """Replay Chen et al. 2024 Fig. 4 saltation workbook with SHA-256 verification."""
    summary, _ = replay_chen2024_fig4(source)
    text = json.dumps(summary, indent=2)
    if out is not None:
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text, encoding="utf-8")
        typer.echo(f"wrote {out}")
    else:
        typer.echo(text)


@app.command("phase3-cornea")
def phase3_cornea(
    runs_dir: Path = typer.Option(DEFAULT_RUNS, help="Directory for runs/<study>/result.json"),
    workers: int = typer.Option(6, min=1, help="Parallel 3D simulation workers"),
    d5_followup: bool = typer.Option(
        False, help="Run follow-up D5 (+ [Na+]i microelectrode) into runs/phase3-cornea-d5/"
    ),
) -> None:
    """Run preregistered Phase 3 corneal identifiability (P3_id) & rival planner (P3_rivals)."""
    if d5_followup:
        out = run_phase3_cornea_d5_followup(runs_dir=runs_dir)
        typer.echo(f"wrote {out}")
        return
    out = run_phase3_cornea_study(runs_dir=runs_dir, workers=workers)
    typer.echo(f"wrote {out}")


@app.command("phase3-metrology")
def phase3_metrology(
    runs_dir: Path = typer.Option(DEFAULT_RUNS, help="Directory for runs/<study>/result.json"),
) -> None:
    """Run preregistered Phase 3 metrology & sequential deadline benchmark (P3_metrology)."""
    out = run_phase3_metrology_study(runs_dir=runs_dir)
    typer.echo(f"wrote {out}")


@app.command("rehearse")
def rehearse(
    runs_dir: Path = typer.Option(DEFAULT_RUNS, help="Directory for runs/<study>/result.json"),
    bundle_out: Path = typer.Option(
        DEFAULT_BUNDLE_OUT, help="Path for exported 3D sender-boundary .tbundle"
    ),
) -> None:
    """Run preregistered Phase D Adamala-Levin-Pasca assembloid rehearsal (AS1-AS6)."""
    out = run_assembloid_rehearsal_study(runs_dir=runs_dir, bundle_out=bundle_out)
    typer.echo(f"wrote {out}")


if __name__ == "__main__":
    app()
