"""CLI for ``bio-compiler``: empirical replays, Phase 3 identifiability, and experiment planner."""

from __future__ import annotations

import json
from pathlib import Path

import typer

from biocompiler.compiler import compile_and_run, load_program
from biocompiler.cornea_rivals_v2 import run_phase3_cornea_c3c4_study
from biocompiler.empirical import (
    DEFAULT_COLE2019_CSV,
    DEFAULT_WORKBENCH_ZIP,
    replay_chen2024_fig3,
    replay_chen2024_fig4,
    replay_cole2019_cv,
)
from biocompiler.memory import DEFAULT_MEMORY_BUNDLE, run_bioelectric_memory_study
from biocompiler.prospective import (
    freeze_prospective_manifest,
    load_prospective_spec,
    score_prospective_dataset,
)
from biocompiler.registry import DEFAULT_REGISTRY_PATH, load_registry
from biocompiler.rehearsal import DEFAULT_BUNDLE_OUT, run_assembloid_rehearsal_study
from biocompiler.studies import (
    DEFAULT_RUNS,
    run_phase3_cornea_d5_followup,
    run_phase3_cornea_study,
    run_phase3_metrology_study,
)

app = typer.Typer(no_args_is_help=True, add_completion=False)


def _guard_frozen_record(runs_dir: Path, study_name: str, overwrite: bool) -> None:
    """Refuse to overwrite an existing frozen study record unless --overwrite is explicit."""
    target = runs_dir / study_name / "result.json"
    if target.exists() and not overwrite:
        raise typer.BadParameter(
            f"Refusing to overwrite frozen record {target}. "
            f"Pass --runs-dir <fresh_dir> for a new run, or --overwrite to replace."
        )


def _write_or_echo_json(payload: dict, out: Path | None, overwrite: bool) -> None:
    text = json.dumps(payload, indent=2)
    if out is not None:
        if out.exists() and not overwrite:
            raise typer.BadParameter(
                f"Refusing to overwrite existing output {out}. Pass --overwrite to replace."
            )
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text + "\n", encoding="utf-8")
        typer.echo(f"wrote {out}")
    else:
        typer.echo(text)


@app.command("replay-chen2024")
def replay_chen2024(
    source: Path = typer.Option(
        DEFAULT_WORKBENCH_ZIP,
        help="Path to chen2024_fig4.xlsx or physiology-workbench.zip",
    ),
    out: Path = typer.Option(None, help="Optional JSON output path"),
    overwrite: bool = typer.Option(
        False, help="Explicitly allow replacing an existing output file"
    ),
) -> None:
    """Replay Chen et al. 2024 Fig. 4 saltation workbook with SHA-256 verification."""
    summary, _ = replay_chen2024_fig4(source)
    _write_or_echo_json(summary, out, overwrite)


@app.command("replay-chen2024-fig3")
def replay_chen2024_fig3_cmd(
    source: Path = typer.Option(
        DEFAULT_WORKBENCH_ZIP,
        help="Path to chen2024_fig3.xlsx (MOESM5_ESM.xlsx) or physiology-workbench.zip",
    ),
    out: Path = typer.Option(None, help="Optional JSON output path"),
    overwrite: bool = typer.Option(
        False, help="Explicitly allow replacing an existing output file"
    ),
) -> None:
    """Replay Chen et al. 2024 Fig. 3b Fura-2 & Fig. 3f CaV1.2 patch-clamp workbook."""
    summary = replay_chen2024_fig3(source)
    _write_or_echo_json(summary, out, overwrite)


@app.command("replay-cole2019-cv")
def replay_cole2019_cv_cmd(
    csv_path: Path = typer.Option(
        DEFAULT_COLE2019_CSV,
        help="Path to cole2019_table_s1_daily_cv.csv",
    ),
    out: Path = typer.Option(None, help="Optional JSON output path"),
    overwrite: bool = typer.Option(
        False, help="Explicitly allow replacing an existing output file"
    ),
) -> None:
    """Replay Cole et al. 2019 Table S1 multi-day CFPS within-day vs cross-day CV contract."""
    summary = replay_cole2019_cv(csv_path)
    _write_or_echo_json(summary, out, overwrite)


@app.command("phase3-cornea")
def phase3_cornea(
    runs_dir: Path = typer.Option(DEFAULT_RUNS, help="Directory for runs/<study>/result.json"),
    workers: int = typer.Option(6, min=1, help="Parallel 3D simulation workers"),
    d5_followup: bool = typer.Option(
        False, help="Run follow-up D5 (+ [Na+]i microelectrode) into runs/phase3-cornea-d5/"
    ),
    overwrite: bool = typer.Option(
        False, help="Explicitly allow replacing an existing frozen result.json"
    ),
) -> None:
    """Run preregistered Phase 3 corneal identifiability (P3_id) & rival planner (P3_rivals)."""
    if d5_followup:
        _guard_frozen_record(runs_dir, "phase3-cornea-d5", overwrite)
        out = run_phase3_cornea_d5_followup(runs_dir=runs_dir)
        typer.echo(f"wrote {out}")
        return
    _guard_frozen_record(runs_dir, "phase3-cornea", overwrite)
    out = run_phase3_cornea_study(runs_dir=runs_dir, workers=workers)
    typer.echo(f"wrote {out}")


@app.command("phase3-cornea-rivals")
def phase3_cornea_rivals(
    runs_dir: Path = typer.Option(DEFAULT_RUNS, help="Directory for runs/<study>/result.json"),
    workers: int = typer.Option(6, min=1, help="Parallel 3D simulation workers"),
    overwrite: bool = typer.Option(
        False, help="Explicitly allow replacing an existing frozen result.json"
    ),
) -> None:
    """Run preregistered 3-way corneal rival study C1 vs C3 vs C4 (P3_c3c4)."""
    _guard_frozen_record(runs_dir, "phase3-cornea-c3c4", overwrite)
    out = run_phase3_cornea_c3c4_study(runs_dir=runs_dir, workers=workers)
    typer.echo(f"wrote {out}")


@app.command("phase3-metrology")
def phase3_metrology(
    runs_dir: Path = typer.Option(DEFAULT_RUNS, help="Directory for runs/<study>/result.json"),
    overwrite: bool = typer.Option(
        False, help="Explicitly allow replacing an existing frozen result.json"
    ),
) -> None:
    """Run preregistered Phase 3 metrology & sequential deadline benchmark (P3_metrology)."""
    _guard_frozen_record(runs_dir, "phase3-metrology", overwrite)
    out = run_phase3_metrology_study(runs_dir=runs_dir)
    typer.echo(f"wrote {out}")


@app.command("rehearse")
def rehearse(
    runs_dir: Path = typer.Option(DEFAULT_RUNS, help="Directory for runs/<study>/result.json"),
    bundle_out: Path = typer.Option(
        DEFAULT_BUNDLE_OUT, help="Path for exported 3D sender-boundary .tbundle"
    ),
    overwrite: bool = typer.Option(
        False, help="Explicitly allow replacing an existing frozen result.json"
    ),
) -> None:
    """Run preregistered Phase D Adamala-Levin-Pasca assembloid rehearsal (AS1-AS6)."""
    _guard_frozen_record(runs_dir, "assembloid-rehearsal", overwrite)
    out = run_assembloid_rehearsal_study(runs_dir=runs_dir, bundle_out=bundle_out)
    typer.echo(f"wrote {out}")


@app.command("memory")
def memory(
    runs_dir: Path = typer.Option(DEFAULT_RUNS, help="Directory for runs/<study>/result.json"),
    bundle_out: Path = typer.Option(
        DEFAULT_MEMORY_BUNDLE, help="Path for exported 3D memory-boundary .tbundle"
    ),
    overwrite: bool = typer.Option(
        False, help="Explicitly allow replacing an existing frozen result.json"
    ),
) -> None:
    """Run preregistered Kir2p1+Nav1p3 bioelectric memory & closed-loop CaV1.2 study."""
    _guard_frozen_record(runs_dir, "bioelectric-memory", overwrite)
    out = run_bioelectric_memory_study(runs_dir=runs_dir, bundle_out=bundle_out)
    typer.echo(f"wrote {out}")


@app.command("compile")
def compile_program(
    program_path: Path = typer.Argument(..., help="Path to a bio-program/v1 YAML specification"),
    bundle_out: Path = typer.Option(None, help="Optional path to export a validated .tbundle"),
    out: Path = typer.Option(None, help="Optional JSON output path for the 3-valued verdict"),
) -> None:
    """Compile and execute a declarative YAML bio-program with 3-valued contract verification."""
    prog = load_program(program_path)
    result = compile_and_run(prog, bundle_out=bundle_out)
    text = json.dumps(result, indent=2)
    if out is not None:
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text + "\n", encoding="utf-8")
        typer.echo(f"wrote {out}")
    else:
        typer.echo(text)


@app.command("lookup")
def lookup_registry(
    query: str = typer.Argument("", help="Substring to search across parameters & benchmarks"),
    registry_path: Path = typer.Option(DEFAULT_REGISTRY_PATH, help="Path to registry.yaml"),
) -> None:
    """Query the provenance-verdicted biophysical parameter & wet-lab benchmark registry."""
    reg = load_registry(registry_path)
    hits = reg.search(query)
    payload = [e.model_dump(mode="json") for e in hits]
    typer.echo(json.dumps(payload, indent=2))


@app.command("prospective-freeze")
def prospective_freeze(
    spec_path: Path = typer.Argument(..., help="Path to partner baseline YAML/JSON spec"),
    out: Path = typer.Option(..., help="Destination path for sealed prediction_manifest.json"),
) -> None:
    """Seal a SHA-256-hashed 3D-vs-0D corneal prediction manifest prior to unblinding."""
    spec = load_prospective_spec(spec_path)
    written = freeze_prospective_manifest(spec, out)
    doc = json.loads(written.read_text(encoding="utf-8"))
    typer.echo(f"wrote {written} (manifest_sha256={doc['manifest_sha256']})")


@app.command("prospective-score")
def prospective_score(
    manifest: Path = typer.Argument(..., help="Sealed prediction_manifest.json"),
    data_csv: Path = typer.Argument(..., help="Blinded per-cornea CSV measurements"),
    out: Path = typer.Option(..., help="Destination path for scorecard.json"),
) -> None:
    """Verify manifest SHA-256 and score a blinded corneal CSV against 3D and 0D predictions."""
    written = score_prospective_dataset(manifest, data_csv, out)
    typer.echo(f"wrote {written}")


if __name__ == "__main__":
    app()
