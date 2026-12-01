"""Inference backends (real CellGemma on MPS/CUDA/CPU and deterministic offline MockBackend)
plus multi-replicate aggregation for reproducible perturbation statistics.
"""

from __future__ import annotations

import logging
import time
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Any, Protocol

import numpy as np
import torch

from cellgemma_adapter.baselines import BaselineProfile
from cellgemma_adapter.decoder import (
    DEFAULT_MODEL_ID,
    LoadedDecoder,
    compute_mean_shift_baseline,
    reconstruct_expression,
)
from cellgemma_adapter.prompt import (
    EOT_TOKEN,
    ParsedResiduals,
    build_prompt,
    parse_residual_genes,
    wrap_gemma4_turn,
)

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class GenerationSample:
    seed: int
    raw_text: str
    parsed: ParsedResiduals
    elapsed_s: float
    predicted_lfc: np.ndarray | None = None
    predicted_expr: np.ndarray | None = None


@dataclass(frozen=True)
class GeneAggregate:
    symbol: str
    up_count: int
    down_count: int
    replicates: int
    up_rate: float
    down_rate: float
    net_direction: str  # "up", "down", "mixed", "none"
    mean_rank: float | None
    std_rank: float | None
    mean_lfc: float | None = None
    std_lfc: float | None = None
    mean_pred_expr: float | None = None


@dataclass(frozen=True)
class PerturbationResult:
    baseline_name: str
    perturbation_id: str
    perturbation_text: str
    mode: str  # "stage1_rank_only" | "stage2_matched" | "uncalibrated_proxy_decoder"
    decoder_dataset: str | None
    replicates: int
    seeds: tuple[int, ...]
    temperature: float
    prompt_chars: int
    missing_mean_delta_genes: int
    samples: tuple[GenerationSample, ...]
    genes: dict[str, GeneAggregate]
    top_up: tuple[dict[str, Any], ...]
    top_down: tuple[dict[str, Any], ...]
    mean_pairwise_jaccard_top50: float | None
    elapsed_s: float


class PredictorBackend(Protocol):
    name: str
    model_id: str
    revision: str | None
    device: str
    dtype: str

    def generate(
        self,
        prompt: str,
        seed: int,
        temperature: float = 0.7,
        max_new_tokens: int = 8192,
    ) -> str: ...


def resolve_device(requested: str = "auto") -> str:
    if requested != "auto":
        return requested
    if torch.cuda.is_available():
        return "cuda"
    if torch.backends.mps.is_available():
        return "mps"
    return "cpu"


class CellGemmaBackend:
    """Real google/cellgemma-e4b inference via Hugging Face transformers."""

    def __init__(
        self,
        model_id: str = DEFAULT_MODEL_ID,
        revision: str | None = None,
        device: str = "auto",
        dtype: str = "bfloat16",
    ) -> None:
        from huggingface_hub import HfApi
        from transformers import AutoModelForCausalLM, AutoTokenizer

        self.name = "cellgemma"
        self.model_id = model_id
        self.device = resolve_device(device)
        self.dtype = dtype
        torch_dtype = getattr(torch, dtype)

        try:
            info = HfApi().model_info(model_id, revision=revision)
            self.revision = info.sha
        except Exception:  # noqa: BLE001
            self.revision = revision

        logger.info(
            "Loading %s (rev=%s) on device=%s dtype=%s",
            model_id,
            self.revision,
            self.device,
            dtype,
        )
        self.tokenizer = AutoTokenizer.from_pretrained(model_id, revision=revision)
        if self.device == "cuda":
            self.model = AutoModelForCausalLM.from_pretrained(
                model_id, revision=revision, device_map="auto", dtype=torch_dtype
            ).eval()
        else:
            self.model = (
                AutoModelForCausalLM.from_pretrained(
                    model_id, revision=revision, dtype=torch_dtype
                )
                .to(self.device)
                .eval()
            )
        eot_id = self.tokenizer.convert_tokens_to_ids(EOT_TOKEN)
        self.eos_ids = [
            tid
            for tid in (self.tokenizer.eos_token_id, eot_id)
            if isinstance(tid, int) and tid >= 0
        ]

    def generate(
        self,
        prompt: str,
        seed: int,
        temperature: float = 0.7,
        max_new_tokens: int = 8192,
    ) -> str:
        torch.manual_seed(seed)
        if self.device == "cuda":
            torch.cuda.manual_seed_all(seed)
        elif self.device == "mps" and hasattr(torch.mps, "manual_seed"):
            torch.mps.manual_seed(seed)

        wrapped = wrap_gemma4_turn(prompt)
        inputs = self.tokenizer(
            wrapped,
            return_tensors="pt",
            add_special_tokens=False,
        ).to(self.model.device)

        do_sample = temperature > 0.0
        gen_kwargs: dict[str, Any] = {
            "max_new_tokens": max_new_tokens,
            "do_sample": do_sample,
            "pad_token_id": self.tokenizer.pad_token_id,
            "eos_token_id": self.eos_ids,
        }
        if do_sample:
            gen_kwargs["temperature"] = temperature

        with torch.no_grad():
            outputs = self.model.generate(**inputs, **gen_kwargs)

        new_tokens = outputs[0, inputs["input_ids"].shape[1] :]
        return self.tokenizer.decode(new_tokens, skip_special_tokens=True).strip()


@dataclass
class MockBackend:
    """Deterministic offline stub backend for unit tests and dry runs."""

    responses: dict[str, str] = field(default_factory=dict)
    default_response: str = "+TRPV3 +GJA1 +STAT1 +ISG15 -SCNN1A -CLDN1 -KCNC4"
    name: str = "mock"
    model_id: str = "mock/cellgemma-e4b"
    revision: str | None = "mock-0000000"
    device: str = "cpu"
    dtype: str = "float32"

    def generate(
        self,
        prompt: str,
        seed: int,
        temperature: float = 0.7,
        max_new_tokens: int = 8192,
    ) -> str:
        del temperature, max_new_tokens
        for key, text in self.responses.items():
            if key in prompt:
                return text
        # Deterministic seed-dependent order/subset variation only if caller requests >1 seed
        # with default_response, keeping the core hits stable.
        toks = self.default_response.split()
        rng = np.random.default_rng(seed)
        if len(toks) > 4 and rng.random() < 0.25:
            return " ".join(toks[:-1])
        return self.default_response


def _pairwise_jaccard(sets: list[set[str]]) -> float | None:
    if len(sets) < 2:
        return None
    scores: list[float] = []
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            union = sets[i] | sets[j]
            scores.append(1.0 if not union else len(sets[i] & sets[j]) / len(union))
    return float(np.mean(scores))


def run_perturbation(
    backend: PredictorBackend,
    profile: BaselineProfile,
    perturbation_id: str,
    perturbation_text: str,
    decoder: LoadedDecoder | None = None,
    allow_uncalibrated_decoder: bool = False,
    replicates: int = 3,
    base_seed: int = 20261201,
    temperature: float = 0.7,
    max_new_tokens: int = 2048,
    top_k: int = 1000,
) -> PerturbationResult:
    """Run CellGemma for one (baseline, perturbation) pair over ``replicates`` seeded draws.

    Decoder discipline:
    - If ``decoder is None`` -> ``stage1_rank_only`` (mean-shift baseline equals control).
    - If ``decoder`` matches ``profile.matched_decoder`` -> ``stage2_matched`` (calibrated LFC).
    - If ``decoder`` does NOT match ``profile.matched_decoder``:
      raises ``ValueError`` unless ``allow_uncalibrated_decoder=True``, in which case outputs
      are explicitly tagged ``uncalibrated_proxy_decoder``.
    """
    if replicates < 1:
        raise ValueError("replicates must be >= 1")

    if decoder is None:
        mode = "stage1_rank_only"
        calibrated = False
        baseline_expr, missing_mean = compute_mean_shift_baseline(
            profile.genes, profile.expression, None
        )
    elif profile.matched_decoder == decoder.dataset:
        mode = "stage2_matched"
        calibrated = True
        baseline_expr, missing_mean = compute_mean_shift_baseline(
            profile.genes, profile.expression, decoder.mean_deltas
        )
    else:
        if not allow_uncalibrated_decoder:
            raise ValueError(
                f"Decoder {decoder.dataset!r} does not match baseline {profile.name!r} "
                f"(matched_decoder={profile.matched_decoder!r}). Use Stage 1 rank-only mode "
                "(decoder=None) or pass allow_uncalibrated_decoder=True."
            )
        mode = "uncalibrated_proxy_decoder"
        calibrated = False
        baseline_expr, missing_mean = compute_mean_shift_baseline(
            profile.genes, profile.expression, decoder.mean_deltas
        )

    prompt = build_prompt(
        perturbation_text, profile.genes, profile.expression, baseline_expr, top_k=top_k
    )
    valid_genes = set(profile.genes)
    seeds = tuple(base_seed + r for r in range(replicates))
    samples: list[GenerationSample] = []

    t0 = time.perf_counter()
    for seed in seeds:
        ts = time.perf_counter()
        raw_text = backend.generate(
            prompt, seed=seed, temperature=temperature, max_new_tokens=max_new_tokens
        )
        parsed = parse_residual_genes(raw_text, valid_genes=valid_genes)
        pred_lfc: np.ndarray | None = None
        pred_expr: np.ndarray | None = None
        if decoder is not None:
            rec = reconstruct_expression(
                parsed.up,
                parsed.down,
                profile.genes,
                profile.expression,
                baseline_expr,
                decoder.decoder,
                decoder_dataset=decoder.dataset,
                calibrated=calibrated,
            )
            pred_lfc = rec.predicted_lfc
            pred_expr = rec.predicted_expr
        samples.append(
            GenerationSample(
                seed=seed,
                raw_text=raw_text,
                parsed=parsed,
                elapsed_s=time.perf_counter() - ts,
                predicted_lfc=pred_lfc,
                predicted_expr=pred_expr,
            )
        )
    elapsed_total = time.perf_counter() - t0

    up_counts: dict[str, int] = defaultdict(int)
    down_counts: dict[str, int] = defaultdict(int)
    ranks: dict[str, list[int]] = defaultdict(list)
    top50_sets: list[set[str]] = []

    for s in samples:
        for r_idx, g in enumerate(s.parsed.up, start=1):
            up_counts[g] += 1
            ranks[g].append(r_idx)
        for r_idx, g in enumerate(s.parsed.down, start=1):
            down_counts[g] += 1
            ranks[g].append(r_idx)
        signed_top = {f"+{g}" for g in s.parsed.up[:50]} | {f"-{g}" for g in s.parsed.down[:50]}
        top50_sets.append(signed_top)

    gene_to_idx = {g: i for i, g in enumerate(profile.genes)}
    all_hit_genes = set(up_counts) | set(down_counts)
    lfc_stack = (
        np.stack([s.predicted_lfc for s in samples if s.predicted_lfc is not None], axis=0)
        if decoder is not None
        else None
    )
    expr_stack = (
        np.stack([s.predicted_expr for s in samples if s.predicted_expr is not None], axis=0)
        if decoder is not None
        else None
    )

    agg: dict[str, GeneAggregate] = {}
    for sym in sorted(all_hit_genes):
        uc, dc = up_counts[sym], down_counts[sym]
        ur, dr = uc / replicates, dc / replicates
        if uc > 0 and dc == 0:
            direction = "up"
        elif dc > 0 and uc == 0:
            direction = "down"
        elif uc > 0 and dc > 0:
            direction = "mixed"
        else:
            direction = "none"
        rlist = ranks[sym]
        idx = gene_to_idx[sym]
        mean_lfc = float(lfc_stack[:, idx].mean()) if lfc_stack is not None else None
        std_lfc = float(lfc_stack[:, idx].std()) if lfc_stack is not None else None
        mean_expr = float(expr_stack[:, idx].mean()) if expr_stack is not None else None
        agg[sym] = GeneAggregate(
            symbol=sym,
            up_count=uc,
            down_count=dc,
            replicates=replicates,
            up_rate=ur,
            down_rate=dr,
            net_direction=direction,
            mean_rank=float(np.mean(rlist)) if rlist else None,
            std_rank=float(np.std(rlist)) if rlist else None,
            mean_lfc=mean_lfc,
            std_lfc=std_lfc,
            mean_pred_expr=mean_expr,
        )

    def _summary_row(item: GeneAggregate) -> dict[str, Any]:
        return {
            "symbol": item.symbol,
            "up_rate": item.up_rate,
            "down_rate": item.down_rate,
            "mean_rank": item.mean_rank,
            "mean_lfc": item.mean_lfc,
        }

    up_sorted = sorted(
        (g for g in agg.values() if g.up_count > 0),
        key=lambda g: (-g.up_rate, g.mean_rank if g.mean_rank is not None else 1e9, g.symbol),
    )
    down_sorted = sorted(
        (g for g in agg.values() if g.down_count > 0),
        key=lambda g: (-g.down_rate, g.mean_rank if g.mean_rank is not None else 1e9, g.symbol),
    )

    return PerturbationResult(
        baseline_name=profile.name,
        perturbation_id=perturbation_id,
        perturbation_text=perturbation_text,
        mode=mode,
        decoder_dataset=decoder.dataset if decoder is not None else None,
        replicates=replicates,
        seeds=seeds,
        temperature=temperature,
        prompt_chars=len(prompt),
        missing_mean_delta_genes=missing_mean,
        samples=tuple(samples),
        genes=agg,
        top_up=tuple(_summary_row(g) for g in up_sorted[:25]),
        top_down=tuple(_summary_row(g) for g in down_sorted[:25]),
        mean_pairwise_jaccard_top50=_pairwise_jaccard(top50_sets),
        elapsed_s=elapsed_total,
    )
