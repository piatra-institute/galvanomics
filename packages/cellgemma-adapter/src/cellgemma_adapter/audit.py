"""Pre-registered Phase 0 audit checks (G1-G6) for CellGemma in galvanomics.

Tolerances and rules are fixed in ``docs/cellgemma.md`` and ``docs/plan.md`` before running
the model. Outputs are written to ``packages/cellgemma-adapter/runs/phase0/result.json``
in the same JSON ``Record`` schema used by ``episolver`` and ``betse-adapter``.
"""

from __future__ import annotations

import json
import logging
import platform
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
import torch

from cellgemma_adapter import __version__
from cellgemma_adapter.baselines import (
    BaselineProfile,
    load_hf_control,
    load_hpa_cell_type,
    panel_visibility,
)
from cellgemma_adapter.decoder import (
    DEFAULT_MODEL_ID,
    ExpressionDecoder,
    compute_mean_shift_baseline,
    load_decoder,
    load_hf_json,
    reconstruct_expression,
)
from cellgemma_adapter.model import (
    CellGemmaBackend,
    MockBackend,
    PredictorBackend,
    run_perturbation,
)
from cellgemma_adapter.panel import BIOELECTRIC_PANEL, CORE_TRANSPORT_SYMBOLS
from cellgemma_adapter.prompt import (
    PREAMBLE,
    CrisprKnockdown,
    CytokinePerturbation,
    DrugPerturbation,
    build_prompt,
    parse_residual_genes,
    wrap_gemma4_turn,
)

logger = logging.getLogger(__name__)

PACKAGE_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_RUNS = PACKAGE_ROOT / "runs"
NOTE = (
    "Pre-registered Phase 0 checks (G1-G6) fixed in docs/cellgemma.md before running "
    "google/cellgemma-e4b. Machine-checked, not human-confirmed."
)
CANONICAL_ISGS = ("STAT1", "ISG15", "GBP1", "IRF1", "B2M", "IFIT1", "IFIT3", "MX1", "OAS1")


def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, list | tuple):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


class Record:
    def __init__(self, name: str, runs_dir: Path = DEFAULT_RUNS) -> None:
        self.path = runs_dir / name / "result.json"
        env: dict[str, Any] = {
            "cellgemma_adapter": __version__,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "torch": torch.__version__,
        }
        try:
            import transformers

            env["transformers"] = transformers.__version__
        except Exception:  # noqa: BLE001
            env["transformers"] = None
        self.data: dict[str, Any] = {
            "run": name,
            "started_utc": datetime.now(UTC).isoformat(timespec="seconds"),
            "note": NOTE,
            "environment": env,
            "checks": {},
            "reported": {},
        }

    def check(self, cid: str, passed: bool, value: Any, tolerance: str, detail: str) -> None:
        self.data["checks"][cid] = {
            "passed": bool(passed),
            "value": value,
            "tolerance": tolerance,
            "detail": detail,
        }
        logger.info("%s %s: %s (%s)", cid, "PASS" if passed else "FAIL", value, tolerance)

    def report(self, rid: str, value: Any, detail: str) -> None:
        self.data["reported"][rid] = {"value": value, "detail": detail}
        logger.info("%s: %s", rid, value)

    def save(self) -> Path:
        checks = self.data["checks"].values()
        self.data["all_passed"] = all(c["passed"] for c in checks) if checks else None
        self.data["finished_utc"] = datetime.now(UTC).isoformat(timespec="seconds")
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(_jsonable(self.data), indent=2) + "\n", encoding="utf-8")
        return self.path


# ---------------------------------------------------------------------------- G1
def g1_prompt_and_parser(rec: Record, model_id: str | None = None) -> None:
    """Check verbatim prompt layout, parser rank preservation, and optional single-<bos> check."""
    genes = ("SCNN1A", "KCNK1", "ANO1", "TRPV3")
    ctrl = np.array([1.0, 4.0, 0.0, 2.5], dtype=np.float32)
    base = np.array([1.2, 3.8, 0.5, 2.5], dtype=np.float32)
    pert = DrugPerturbation(
        name="Amiloride",
        smiles="C1(=C(N=C(C(=N1)Cl)N)N)C(=O)N=C(N)N",
        concentration="1 mM",
    ).render()
    prompt = build_prompt(pert, genes, ctrl, base, top_k=1000)
    wrapped = wrap_gemma4_turn(prompt)

    sections_ok = (
        prompt.startswith(PREAMBLE)
        and "\n\nSource: KCNK1 TRPV3 SCNN1A\n\n" in prompt
        and "\n\nMean Global prediction: KCNK1 TRPV3 SCNN1A ANO1\nTarget: " in prompt
        and wrapped.startswith("<bos><|turn>user\n")
        and wrapped.endswith("<turn|>\n<|turn>model\n")
    )
    parsed = parse_residual_genes(
        "+TRPV3 -SCNN1A +KCNK1 +TRPV3 -UNKNOWN_GENE +ano1", valid_genes=set(genes)
    )
    parser_ok = (
        parsed.up == ("TRPV3", "KCNK1", "ANO1")
        and parsed.down == ("SCNN1A",)
        and parsed.unknown == ("-UNKNOWN_GENE",)
        and parsed.duplicate_count == 1
    )

    bos_check: dict[str, Any] = {"checked_with_hf_tokenizer": False}
    bos_ok = True
    if model_id is not None:
        from transformers import AutoTokenizer

        tok = AutoTokenizer.from_pretrained(model_id)
        ids = tok(wrapped, add_special_tokens=False)["input_ids"]
        bos_id = tok.bos_token_id
        bos_count = sum(1 for tid in ids if tid == bos_id)
        bos_ok = bos_count == 1 and ids[0] == bos_id
        bos_check = {
            "checked_with_hf_tokenizer": True,
            "bos_token_id": bos_id,
            "bos_count": bos_count,
            "starts_with_bos": ids[0] == bos_id if ids else False,
            "n_tokens": len(ids),
        }

    passed = sections_ok and parser_ok and bos_ok
    rec.check(
        "G1",
        passed,
        {
            "sections_ok": sections_ok,
            "parser_ok": parser_ok,
            "bos_check": bos_check,
        },
        "exact prompt section order, single <bos>, exact +GENE/-GENE rank preservation",
        "Prompt template and output parser fidelity against google/cellgemma-e4b specification",
    )


# ---------------------------------------------------------------------------- G2
def g2_vocab_and_panel_coverage(rec: Record, model_id: str = DEFAULT_MODEL_ID) -> None:
    """Check whole-gene tokenization, kg_sentences, and decoder coverage of BIOELECTRIC_PANEL."""
    from transformers import AutoTokenizer

    tok = AutoTokenizer.from_pretrained(model_id)
    kg = load_hf_json("kg_sentences.json", model_id=model_id)
    kg_upper = {k.upper() for k in kg}

    all_symbols = [e.symbol for e in BIOELECTRIC_PANEL]
    single_token: list[str] = []
    multi_token: dict[str, list[int]] = {}
    for sym in all_symbols:
        # Check whether the bare gene symbol exists directly in the extended vocabulary.
        tid = tok.convert_tokens_to_ids(sym)
        is_single = isinstance(tid, int) and tid >= 0 and tid != tok.unk_token_id
        if is_single:
            single_token.append(sym)
        else:
            multi_token[sym] = tok.encode(sym, add_special_tokens=False)

    in_kg = [s for s in all_symbols if s in kg_upper]
    missing_kg = [s for s in all_symbols if s not in kg_upper]

    decoder_cov: dict[str, Any] = {}
    for ds in ("tahoe", "rpe1", "parse", "l1000"):
        deltas = {
            k.upper() for k in load_hf_json(f"decoders/{ds}/mean_delta_global.json", model_id)
        }
        present = [s for s in all_symbols if s in deltas]
        missing = [s for s in all_symbols if s not in deltas]
        decoder_cov[ds] = {
            "total_decoder_genes": len(deltas),
            "panel_present": len(present),
            "panel_fraction": len(present) / len(all_symbols),
            "missing": missing,
        }

    tok_frac = len(single_token) / len(all_symbols)
    tahoe_frac = decoder_cov["tahoe"]["panel_fraction"]
    parse_frac = decoder_cov["parse"]["panel_fraction"]
    passed = tok_frac >= 0.90 and tahoe_frac >= 0.90 and parse_frac >= 0.90

    rec.check(
        "G2",
        passed,
        {
            "panel_size": len(all_symbols),
            "core_transport_size": len(CORE_TRANSPORT_SYMBOLS),
            "single_token_count": len(single_token),
            "single_token_fraction": tok_frac,
            "non_single_token_genes": multi_token,
            "kg_sentences_count": len(in_kg),
            "kg_sentences_missing": missing_kg,
            "decoders": decoder_cov,
        },
        ">= 90% single-gene tokens and >= 90% coverage in tahoe and parse decoders",
        "Bioelectric panel coverage in tokenizer.json, kg_sentences.json, and pretrained decoders",
    )


# ---------------------------------------------------------------------------- G3
def g3_decoder_invariants(
    rec: Record,
    model_id: str | None = DEFAULT_MODEL_ID,
    datasets: tuple[str, ...] = ("tahoe", "k562"),
    extra_weight_decoders: tuple[str, ...] = ("rpe1", "parse"),
) -> None:
    """Check ExpressionDecoder non-negativity, zero-residual identity, and real weight loading."""
    # 1. Synthetic invariant test (works offline too).
    torch.manual_seed(0)
    synth = ExpressionDecoder(12, [16, 8]).eval()
    genes = ("SCNN1A", "KCNK1", "ANO1", "TRPV3")
    ctrl = np.array([0.0, 0.05, 1.5, 4.0], dtype=np.float32)
    zero_rec = reconstruct_expression((), (), genes, ctrl, ctrl, synth, "synth", calibrated=False)
    zero_ok = bool(
        np.allclose(zero_rec.predicted_expr, ctrl) and np.allclose(zero_rec.residual_vec, 0.0)
    )
    sweep = reconstruct_expression(
        ("SCNN1A", "TRPV3"), ("KCNK1", "ANO1"), genes, ctrl, ctrl, synth, "synth", calibrated=False
    )
    synth_nonneg = bool(
        np.all(np.isfinite(sweep.predicted_expr)) and np.all(sweep.predicted_expr >= 0.0)
    )

    real_checks: dict[str, Any] = {}
    real_ok = True
    if model_id is not None:
        controls_all = load_hf_json("controls_sample.json", model_id=model_id)
        for ds in datasets:
            loaded = load_decoder(ds, model_id=model_id)
            profile = load_hf_control(ds, cell_idx=0, controls_all=controls_all)
            baseline, missing = compute_mean_shift_baseline(
                profile.genes, profile.expression, loaded.mean_deltas
            )
            sample_up = [g for g in ("TRPV3", "GJA1", "ATP1A1") if g in profile.genes]
            sample_dn = [g for g in ("SCNN1A", "CLDN1", "KCNK1") if g in profile.genes]
            r0 = reconstruct_expression(
                (), (), profile.genes, profile.expression, baseline, loaded.decoder, ds, True
            )
            r1 = reconstruct_expression(
                sample_up,
                sample_dn,
                profile.genes,
                profile.expression,
                baseline,
                loaded.decoder,
                ds,
                True,
            )
            ds_ok = (
                bool(np.allclose(r0.predicted_expr, baseline))
                and bool(np.all(np.isfinite(r1.predicted_expr)))
                and float(r1.predicted_expr.min()) >= -1e-6
            )
            real_ok = real_ok and ds_ok
            real_checks[ds] = {
                "matched_control_available": True,
                "input_dim": loaded.input_dim,
                "hidden_dims": list(loaded.hidden_dims),
                "weights_sha256": loaded.weights_sha256,
                "missing_mean_deltas": missing,
                "min_predicted_expr": float(r1.predicted_expr.min()),
                "max_abs_residual": float(np.max(np.abs(r1.residual_vec))),
                "passed": ds_ok,
            }
        # Verify additional pretrained decoders load and preserve non-negativity on synthetic ctrl.
        for ds in extra_weight_decoders:
            loaded = load_decoder(ds, model_id=model_id)
            r1 = reconstruct_expression(
                ("SCNN1A", "TRPV3"),
                ("KCNK1", "ANO1"),
                genes,
                ctrl,
                ctrl,
                loaded.decoder,
                ds,
                False,
            )
            ds_ok = bool(np.all(np.isfinite(r1.predicted_expr))) and float(
                r1.predicted_expr.min()
            ) >= -1e-6
            real_ok = real_ok and ds_ok
            real_checks[ds] = {
                "matched_control_available": ds in controls_all,
                "input_dim": loaded.input_dim,
                "hidden_dims": list(loaded.hidden_dims),
                "weights_sha256": loaded.weights_sha256,
                "min_predicted_expr_synth": float(r1.predicted_expr.min()),
                "passed": ds_ok,
            }

    passed = zero_ok and synth_nonneg and real_ok
    rec.check(
        "G3",
        passed,
        {
            "synthetic_zero_identity": zero_ok,
            "synthetic_nonnegative": synth_nonneg,
            "pretrained_decoders": real_checks,
        },
        "zero residual == baseline; all reconstructed expressions finite and >= 0",
        "Stage 2 ExpressionDecoder mathematical invariants and pretrained weight verification",
    )


# ---------------------------------------------------------------------------- G5
def g5_source_visibility(
    rec: Record,
    model_id: str | None = DEFAULT_MODEL_ID,
    hpa_path: Path | None = None,
) -> None:
    """Reported diagnostic: which bioelectric genes enter the top-1,000 Source: window."""
    profiles: list[BaselineProfile] = []
    errors: dict[str, str] = {}
    for cell_type in ("Basal keratinocytes", "Suprabasal keratinocytes"):
        try:
            profiles.append(load_hpa_cell_type(cell_type, path=hpa_path))
        except Exception as exc:  # noqa: BLE001
            errors[f"hpa:{cell_type}"] = str(exc)

    if model_id is not None:
        try:
            controls_all = load_hf_json("controls_sample.json", model_id=model_id)
            for ds, idx in (("tahoe", 68), ("tahoe", 0), ("k562", 0)):
                if ds in controls_all and idx < len(controls_all[ds]["cells"]):
                    profiles.append(load_hf_control(ds, cell_idx=idx, controls_all=controls_all))
        except Exception as exc:  # noqa: BLE001
            errors["hf_controls"] = str(exc)

    visibility = {p.name: panel_visibility(p, BIOELECTRIC_PANEL, top_k=1000) for p in profiles}
    rec.report(
        "G5",
        {"profiles": visibility, "errors": errors},
        "Diagnostic (not gated): visibility of curated bioelectric panel in CellGemma's "
        "top-1,000 Source: gene sentence on human HPA keratinocytes and epithelial controls",
    )


# ---------------------------------------------------------------------------- G4 & G6 (live/mock)
def g4_determinism_and_stability(
    rec: Record,
    backend: PredictorBackend,
    profile: BaselineProfile,
    perturbation_text: str,
    seed: int = 20261201,
    replicates: int = 3,
    max_new_tokens: int = 512,
) -> None:
    """Check exact same-seed reproducibility and multi-replicate Jaccard stability."""
    r_a = run_perturbation(
        backend,
        profile,
        "g4-repeat-a",
        perturbation_text,
        decoder=None,
        replicates=1,
        base_seed=seed,
        temperature=0.0,
        max_new_tokens=max_new_tokens,
    )
    r_b = run_perturbation(
        backend,
        profile,
        "g4-repeat-b",
        perturbation_text,
        decoder=None,
        replicates=1,
        base_seed=seed,
        temperature=0.0,
        max_new_tokens=max_new_tokens,
    )
    exact_greedy = r_a.samples[0].raw_text == r_b.samples[0].raw_text

    r_stoch = run_perturbation(
        backend,
        profile,
        "g4-stochastic",
        perturbation_text,
        decoder=None,
        replicates=replicates,
        base_seed=seed,
        temperature=0.7,
        max_new_tokens=max_new_tokens,
    )
    rec.check(
        "G4",
        exact_greedy,
        {
            "backend": backend.name,
            "device": backend.device,
            "dtype": backend.dtype,
            "revision": backend.revision,
            "greedy_exact_match": exact_greedy,
            "greedy_n_up": len(r_a.samples[0].parsed.up),
            "greedy_n_down": len(r_a.samples[0].parsed.down),
            "stochastic_replicates": replicates,
            "mean_pairwise_jaccard_top50": r_stoch.mean_pairwise_jaccard_top50,
            "elapsed_s": r_a.elapsed_s + r_b.elapsed_s + r_stoch.elapsed_s,
        },
        "exact match for repeated temperature=0.0 draw with same seed",
        "Determinism (greedy) and stochastic stability (temperature=0.7, top-50 Jaccard)",
    )


def g6_biological_sanity(
    rec: Record,
    backend: PredictorBackend,
    profile: BaselineProfile,
    kg_sentences: dict[str, str],
    decoder_dataset: str | None = None,
    model_id: str = DEFAULT_MODEL_ID,
    max_new_tokens: int = 1024,
) -> None:
    """Reported biological sanity check: IFNG cytokine response (canonical ISGs) + SCNN1A KO."""
    ifng_text = CytokinePerturbation(gene="IFNG").render(kg_sentences)
    decoder = (
        load_decoder(decoder_dataset, model_id=model_id)
        if decoder_dataset is not None and profile.matched_decoder == decoder_dataset
        else None
    )
    ifng_res = run_perturbation(
        backend,
        profile,
        "g6-ifng",
        ifng_text,
        decoder=decoder,
        replicates=2,
        base_seed=20261210,
        temperature=0.7,
        max_new_tokens=max_new_tokens,
    )
    isg_hits = {
        g: {
            "up_rate": ifng_res.genes[g].up_rate,
            "down_rate": ifng_res.genes[g].down_rate,
            "mean_rank": ifng_res.genes[g].mean_rank,
            "mean_lfc": ifng_res.genes[g].mean_lfc,
        }
        for g in CANONICAL_ISGS
        if g in ifng_res.genes
    }
    up_isgs = [g for g, v in isg_hits.items() if v["up_rate"] > 0]

    ko_summary: dict[str, Any] = {}
    if "SCNN1A" in kg_sentences:
        ko_text = CrisprKnockdown(gene="SCNN1A").render(kg_sentences)
        ko_res = run_perturbation(
            backend,
            profile,
            "g6-scnn1a-ko",
            ko_text,
            decoder=decoder,
            replicates=2,
            base_seed=20261220,
            temperature=0.7,
            max_new_tokens=max_new_tokens,
        )
        panel_syms = {e.symbol for e in BIOELECTRIC_PANEL}
        ko_summary = {
            "mode": ko_res.mode,
            "top_up": list(ko_res.top_up[:10]),
            "top_down": list(ko_res.top_down[:10]),
            "bioelectric_hits": {
                g: {
                    "net_direction": agg.net_direction,
                    "up_rate": agg.up_rate,
                    "down_rate": agg.down_rate,
                    "mean_rank": agg.mean_rank,
                    "mean_lfc": agg.mean_lfc,
                }
                for g, agg in ko_res.genes.items()
                if g in panel_syms
            },
            "elapsed_s": ko_res.elapsed_s,
        }

    rec.report(
        "G6",
        {
            "baseline": profile.name,
            "backend": backend.name,
            "ifng_mode": ifng_res.mode,
            "ifng_up_isgs": up_isgs,
            "ifng_isg_hits": isg_hits,
            "ifng_top_up": list(ifng_res.top_up[:15]),
            "ifng_top_down": list(ifng_res.top_down[:15]),
            "ifng_elapsed_s": ifng_res.elapsed_s,
            "scnn1a_knockdown": ko_summary,
        },
        "Reported sanity check: canonical interferon-stimulated genes under IFNG cytokine "
        "plus SCNN1A CRISPR knockdown bioelectric readout",
    )


def run_phase0_audit(
    only: list[str] | None = None,
    live: bool = False,
    offline: bool = False,
    device: str = "auto",
    model_id: str = DEFAULT_MODEL_ID,
    runs_dir: Path = DEFAULT_RUNS,
    hpa_path: Path | None = None,
    max_new_tokens: int = 1024,
) -> Path:
    """Run Phase 0 audit checks G1-G6 and write runs/phase0/result.json."""
    selected = set(only) if only else {"G1", "G2", "G3", "G5"} | ({"G4", "G6"} if live else set())
    rec = Record("phase0", runs_dir=runs_dir)
    rec.data["model_id"] = model_id
    rec.data["live"] = live
    rec.data["offline"] = offline

    if "G1" in selected:
        g1_prompt_and_parser(rec, model_id=None if offline else model_id)
    if "G2" in selected and not offline:
        g2_vocab_and_panel_coverage(rec, model_id=model_id)
    if "G3" in selected:
        g3_decoder_invariants(rec, model_id=None if offline else model_id)
    if "G5" in selected:
        g5_source_visibility(rec, model_id=None if offline else model_id, hpa_path=hpa_path)

    if "G4" in selected or "G6" in selected:
        if live:
            backend: PredictorBackend = CellGemmaBackend(model_id=model_id, device=device)
            kg_raw = load_hf_json("kg_sentences.json", model_id=model_id)
            kg = {k.upper(): str(v) for k, v in kg_raw.items()}
            profile = load_hf_control("tahoe", cell_idx=68, model_id=model_id)
            decoder_ds: str | None = "tahoe"
        else:
            backend = MockBackend()
            kg = {
                "IFNG": "IFNG encodes interferon gamma, activating STAT1 and ISG15.",
                "SCNN1A": "SCNN1A encodes the alpha subunit of the epithelial sodium channel.",
            }
            synth_genes = tuple(e.symbol for e in BIOELECTRIC_PANEL) + CANONICAL_ISGS
            profile = BaselineProfile(
                name="mock:keratinocyte",
                source="synthetic",
                assay_kind="mock",
                matched_decoder=None,
                genes=synth_genes,
                expression=np.linspace(5.0, 0.5, len(synth_genes), dtype=np.float32),
                metadata={},
                sha256="mock",
            )
            decoder_ds = None

        if "G4" in selected:
            g4_determinism_and_stability(
                rec,
                backend=backend,
                profile=profile,
                perturbation_text=CytokinePerturbation(gene="IFNG").render(kg),
                max_new_tokens=min(max_new_tokens, 512),
            )
        if "G6" in selected:
            g6_biological_sanity(
                rec,
                backend=backend,
                profile=profile,
                kg_sentences=kg,
                decoder_dataset=decoder_ds,
                model_id=model_id,
                max_new_tokens=max_new_tokens,
            )

    return rec.save()
