"""Preregistered YAML bioelectric perturbation screening runner.

Hashes the resolved screen specification before executing any model draws, aggregates
multi-replicate hits over the curated bioelectric gene panel, tags every result with its
exact inference mode (``stage1_rank_only``, ``stage2_matched``, or
``uncalibrated_proxy_decoder``), and writes ``runs/<name>/result.json`` and ``summary.md``.
"""

from __future__ import annotations

import hashlib
import json
import logging
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field

from cellgemma_adapter.audit import DEFAULT_RUNS, Record, _jsonable
from cellgemma_adapter.baselines import (
    BaselineProfile,
    load_csv_profile,
    load_hf_control,
    load_hpa_cell_type,
    panel_visibility,
)
from cellgemma_adapter.decoder import DEFAULT_MODEL_ID, LoadedDecoder, load_decoder, load_hf_json
from cellgemma_adapter.model import (
    CellGemmaBackend,
    MockBackend,
    PerturbationResult,
    PredictorBackend,
    run_perturbation,
)
from cellgemma_adapter.panel import BIOELECTRIC_PANEL, PANEL_BY_SYMBOL
from cellgemma_adapter.prompt import PerturbationSpec

logger = logging.getLogger(__name__)


class BaselineSpec(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    kind: Literal["hf_control", "hpa", "csv"]
    label: str = ""
    dataset: str | None = None
    cell_idx: int = 0
    cell_type: str | None = None
    path: str | None = None
    gene_col: str = "gene"
    expr_col: str = "expression"
    apply_log1p: bool = False


class ScreenConfig(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    name: str
    description: str = ""
    model_id: str = DEFAULT_MODEL_ID
    decoder: str | None = Field(
        None,
        description="Matched ExpressionDecoder dataset name; None forces Stage 1 rank-only mode",
    )
    allow_uncalibrated_decoder: bool = False
    replicates: int = Field(3, ge=1)
    base_seed: int = 20261201
    temperature: float = Field(0.7, ge=0.0)
    max_new_tokens: int = Field(1024, ge=32)
    top_k: int = Field(1000, ge=10)
    baselines: tuple[BaselineSpec, ...]
    perturbations: tuple[PerturbationSpec, ...]


def load_screen_config(path: Path) -> ScreenConfig:
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    return ScreenConfig.model_validate(data)


def config_sha256(cfg: ScreenConfig) -> str:
    return hashlib.sha256(cfg.model_dump_json().encode("utf-8")).hexdigest()


def _resolve_baseline(
    spec: BaselineSpec,
    base_dir: Path,
    model_id: str,
    controls_cache: dict[str, dict],
) -> BaselineProfile:
    if spec.kind == "hf_control":
        if not spec.dataset:
            raise ValueError("hf_control baseline requires 'dataset'")
        if "controls" not in controls_cache:
            controls_cache["controls"] = load_hf_json("controls_sample.json", model_id=model_id)
        return load_hf_control(
            spec.dataset, cell_idx=spec.cell_idx, controls_all=controls_cache["controls"]
        )
    if spec.kind == "hpa":
        if not spec.cell_type:
            raise ValueError("hpa baseline requires 'cell_type'")
        p = (base_dir / spec.path).resolve() if spec.path else None
        return load_hpa_cell_type(spec.cell_type, path=p)
    if spec.kind == "csv":
        if not spec.path:
            raise ValueError("csv baseline requires 'path'")
        return load_csv_profile(
            (base_dir / spec.path).resolve(),
            name=spec.label or None,
            gene_col=spec.gene_col,
            expr_col=spec.expr_col,
            apply_log1p=spec.apply_log1p,
        )
    raise ValueError(f"unsupported baseline kind {spec.kind!r}")


def _panel_hits(result: PerturbationResult) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    for entry in BIOELECTRIC_PANEL:
        agg = result.genes.get(entry.symbol)
        if agg is None:
            continue
        warnings: list[str] = []
        if entry.evidence == "mrna_only":
            warnings.append("mrna_only_no_native_current_in_human_keratinocytes")
        elif entry.evidence == "absent_human_epidermis":
            warnings.append("absent_in_human_epidermis_by_source")
        if result.mode == "uncalibrated_proxy_decoder":
            warnings.append("uncalibrated_proxy_decoder_lfc")
        hits.append(
            {
                "symbol": entry.symbol,
                "protein": entry.protein,
                "category": entry.category,
                "episolver_target": entry.episolver_target,
                "episolver_side": entry.episolver_side,
                "evidence": entry.evidence,
                "verdict": entry.verdict,
                "net_direction": agg.net_direction,
                "up_rate": agg.up_rate,
                "down_rate": agg.down_rate,
                "mean_rank": agg.mean_rank,
                "std_rank": agg.std_rank,
                "mean_lfc": agg.mean_lfc,
                "std_lfc": agg.std_lfc,
                "warnings": warnings,
            }
        )
    hits.sort(
        key=lambda h: (
            -max(h["up_rate"], h["down_rate"]),
            h["mean_rank"] if h["mean_rank"] is not None else 1e9,
            h["symbol"],
        )
    )
    return hits


def render_summary_markdown(record_data: dict[str, Any]) -> str:
    """Render a concise human-readable Markdown report beside result.json."""
    be = record_data["backend"]
    lines = [
        f"# CellGemma bioelectric screen: `{record_data['run']}`",
        "",
        f"- **Config SHA-256:** `{record_data['config_sha256']}`",
        f"- **Backend:** `{be['name']}` (`{be['model_id']}`, "
        f"rev `{be['revision']}`, device `{be['device']}`)",
        "- **Epistemic tag:** `cellgemma_prior_unverified` (transcriptional mRNA prediction, "
        "not functional ion-channel conductance).",
        "",
    ]
    for item in record_data["results"]:
        lines.append(f"## {item['baseline']} × `{item['perturbation_id']}` ({item['mode']})")
        jac = item.get("mean_pairwise_jaccard_top50")
        jac_str = f"{jac:.3f}" if jac is not None else "n/a"
        lines.append(
            f"Replicates: {item['replicates']} | top-50 Jaccard: {jac_str} | "
            f"elapsed: {item['elapsed_s']:.1f} s"
        )
        lines.append("")
        hits = item["panel_hits"]
        if not hits:
            lines.append("_No curated bioelectric panel genes appeared in residual DEGs._")
            lines.append("")
            continue
        lines.append(
            "| Gene | Category | Target | Evidence | Dir | Up/Down rate | Rank | LFC | Warnings |"
        )
        lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        for h in hits:
            rate = f"{h['up_rate']:.2f} / {h['down_rate']:.2f}"
            rank = f"{h['mean_rank']:.1f}" if h["mean_rank"] is not None else "—"
            lfc = f"{h['mean_lfc']:+.3f}" if h["mean_lfc"] is not None else "—"
            warn = ", ".join(h["warnings"]) if h["warnings"] else ""
            lines.append(
                f"| `{h['symbol']}` | {h['category']} | {h['episolver_target'] or '—'} | "
                f"{h['evidence']} | {h['net_direction']} | {rate} | {rank} | {lfc} | {warn} |"
            )
        lines.append("")
    return "\n".join(lines)


def run_screen(
    config: ScreenConfig,
    config_dir: Path,
    backend: PredictorBackend | None = None,
    live: bool = False,
    device: str = "auto",
    runs_dir: Path = DEFAULT_RUNS,
    kg_sentences: dict[str, str] | None = None,
    controls_cache: dict[str, dict] | None = None,
    loaded_decoder: LoadedDecoder | None = None,
) -> Path:
    """Execute a ScreenConfig and write runs/<name>/result.json and summary.md."""
    sha = config_sha256(config)
    rec = Record(config.name, runs_dir=runs_dir)
    rec.data["note"] = (
        "Bioelectric perturbation screen via CellGemma. Config SHA-256 frozen before running. "
        "Predictions are transcriptional priors (cellgemma_prior_unverified), not currents."
    )
    rec.data["source_kind"] = "cellgemma_prior_unverified"
    rec.data["config_sha256"] = sha
    rec.data["config"] = json.loads(config.model_dump_json())

    if backend is None:
        backend = (
            CellGemmaBackend(model_id=config.model_id, device=device) if live else MockBackend()
        )
    rec.data["backend"] = {
        "name": backend.name,
        "model_id": backend.model_id,
        "revision": backend.revision,
        "device": backend.device,
        "dtype": backend.dtype,
    }

    # Persist frozen hash before any inference runs.
    rec.data["results"] = []
    rec.save()

    needs_kg = any(
        p.kind in ("crispr_knockdown", "cytokine")
        or (
            p.kind == "combinatorial"
            and any(i.kind in ("crispr_knockdown", "cytokine") for i in p.items)
        )
        for p in config.perturbations
    )
    if kg_sentences is None and needs_kg:
        if live:
            raw_kg = load_hf_json("kg_sentences.json", model_id=config.model_id)
            kg_sentences = {k.upper(): str(v) for k, v in raw_kg.items()}
        else:
            kg_sentences = {
                sym: f"{sym} encodes {PANEL_BY_SYMBOL[sym].protein}."
                if sym in PANEL_BY_SYMBOL
                else f"{sym} gene."
                for sym in (set(PANEL_BY_SYMBOL) | {"IFNG", "IL1B", "TNF", "EGF", "TGFB1", "MYC"})
            }

    controls = controls_cache if controls_cache is not None else {}
    profiles = [
        _resolve_baseline(bs, config_dir, config.model_id, controls) for bs in config.baselines
    ]
    rec.data["baselines"] = {
        p.name: {
            "source": p.source,
            "assay_kind": p.assay_kind,
            "matched_decoder": p.matched_decoder,
            "sha256": p.sha256,
            "panel_visibility": panel_visibility(p, BIOELECTRIC_PANEL, top_k=config.top_k),
        }
        for p in profiles
    }

    decoder = loaded_decoder
    if decoder is None and config.decoder is not None:
        decoder = load_decoder(config.decoder, model_id=config.model_id)

    results: list[dict[str, Any]] = []
    seed_offset = 0
    for profile in profiles:
        for pert in config.perturbations:
            pert_text = pert.render(kg_sentences)
            use_decoder = decoder
            if (
                use_decoder is not None
                and profile.matched_decoder != use_decoder.dataset
                and not config.allow_uncalibrated_decoder
            ):
                use_decoder = None
            res = run_perturbation(
                backend=backend,
                profile=profile,
                perturbation_id=pert.id_label,
                perturbation_text=pert_text,
                decoder=use_decoder,
                allow_uncalibrated_decoder=config.allow_uncalibrated_decoder,
                replicates=config.replicates,
                base_seed=config.base_seed + seed_offset,
                temperature=config.temperature,
                max_new_tokens=config.max_new_tokens,
                top_k=config.top_k,
            )
            seed_offset += config.replicates
            results.append(
                {
                    "baseline": res.baseline_name,
                    "perturbation_id": res.perturbation_id,
                    "perturbation_text": res.perturbation_text,
                    "mode": res.mode,
                    "decoder_dataset": res.decoder_dataset,
                    "replicates": res.replicates,
                    "seeds": list(res.seeds),
                    "temperature": res.temperature,
                    "prompt_chars": res.prompt_chars,
                    "missing_mean_delta_genes": res.missing_mean_delta_genes,
                    "mean_pairwise_jaccard_top50": res.mean_pairwise_jaccard_top50,
                    "elapsed_s": res.elapsed_s,
                    "n_samples_unknown_tokens": [len(s.parsed.unknown) for s in res.samples],
                    "top_up": list(res.top_up),
                    "top_down": list(res.top_down),
                    "panel_hits": _panel_hits(res),
                }
            )
            rec.data["results"] = results
            rec.save()

    out_path = rec.save()
    summary_md = render_summary_markdown(_jsonable(rec.data))
    (out_path.parent / "summary.md").write_text(summary_md + "\n", encoding="utf-8")
    return out_path
