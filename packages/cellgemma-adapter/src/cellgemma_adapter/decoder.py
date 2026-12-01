"""Stage 2 ExpressionDecoder adapted from the google/cellgemma-e4b model card (Apache 2.0).

Decoders are dataset-specific: they do not transfer across assays with different normalization
or sequencing technologies. Every reconstruction therefore records whether the decoder matched
the baseline dataset or was explicitly used as an uncalibrated proxy.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import safetensors.torch
import torch
from huggingface_hub import hf_hub_download
from torch import nn

DEFAULT_MODEL_ID = "google/cellgemma-e4b"

AVAILABLE_DECODERS = (
    "dong",
    "emeraldbay",
    "hepg2",
    "jurkat",
    "k562",
    "l1000",
    "norman",
    "parse",
    "rpe1",
    "sciplex",
    "tahoe",
    "tisch",
    "vcc",
)


class ExpressionDecoder(nn.Module):
    """MLP decoder predicting expression change relative to baseline.

    Adapted verbatim from the ``google/cellgemma-e4b`` model card so safetensors weights
    load key-for-key. The ELU-like negative clamp keeps ``baseline + delta >= 0``.
    """

    def __init__(self, input_dim: int, hidden_dims: list[int], max_exp_arg: float = 88.0) -> None:
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers: list[nn.Module] = [self.bn0]
        d = input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features: torch.Tensor, control_expression: torch.Tensor) -> torch.Tensor:
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


@dataclass(frozen=True)
class LoadedDecoder:
    dataset: str
    decoder: ExpressionDecoder
    mean_deltas: dict[str, float]
    input_dim: int
    hidden_dims: tuple[int, ...]
    weights_sha256: str


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_hf_json(
    filename: str, model_id: str = DEFAULT_MODEL_ID, revision: str | None = None
) -> dict:
    path = Path(hf_hub_download(model_id, filename, revision=revision))
    with path.open(encoding="utf-8") as f:
        return json.load(f)


def load_decoder(
    dataset: str, model_id: str = DEFAULT_MODEL_ID, revision: str | None = None
) -> LoadedDecoder:
    """Download and construct the named pretrained ExpressionDecoder."""
    if dataset not in AVAILABLE_DECODERS:
        raise ValueError(f"unknown decoder {dataset!r}; available: {AVAILABLE_DECODERS}")
    cfg = load_hf_json(f"decoders/{dataset}/config.json", model_id=model_id, revision=revision)
    decoder = ExpressionDecoder(int(cfg["input_dim"]), list(cfg["hidden_dims"]))
    weights_path = Path(
        hf_hub_download(model_id, f"decoders/{dataset}/model.safetensors", revision=revision)
    )
    decoder.load_state_dict(safetensors.torch.load_file(str(weights_path)))
    decoder.eval()
    raw_deltas = load_hf_json(
        f"decoders/{dataset}/mean_delta_global.json", model_id=model_id, revision=revision
    )
    mean_deltas = {k.upper(): float(v) for k, v in raw_deltas.items()}
    return LoadedDecoder(
        dataset=dataset,
        decoder=decoder,
        mean_deltas=mean_deltas,
        input_dim=int(cfg["input_dim"]),
        hidden_dims=tuple(int(h) for h in cfg["hidden_dims"]),
        weights_sha256=_sha256_file(weights_path),
    )


def compute_mean_shift_baseline(
    genes: list[str] | tuple[str, ...],
    ctrl_expr: np.ndarray,
    mean_deltas: dict[str, float] | None,
) -> tuple[np.ndarray, int]:
    """Compute ``max(0, ctrl_expr + mean_delta_global)``; returns (baseline, missing_genes)."""
    ctrl = np.asarray(ctrl_expr, dtype=np.float32)
    if mean_deltas is None:
        return np.maximum(0.0, ctrl).astype(np.float32), 0
    missing = 0
    mean_vec = np.zeros(len(genes), dtype=np.float32)
    for i, g in enumerate(genes):
        val = mean_deltas.get(g.upper())
        if val is None:
            missing += 1
        else:
            mean_vec[i] = float(val)
    return np.maximum(0.0, ctrl + mean_vec).astype(np.float32), missing


@dataclass(frozen=True)
class Reconstruction:
    predicted_expr: np.ndarray
    predicted_lfc: np.ndarray
    residual_vec: np.ndarray
    decoder_dataset: str
    calibrated: bool


def reconstruct_expression(
    up: list[str] | tuple[str, ...],
    down: list[str] | tuple[str, ...],
    genes: list[str] | tuple[str, ...],
    ctrl_expr: np.ndarray,
    baseline_expr: np.ndarray,
    decoder: ExpressionDecoder,
    decoder_dataset: str,
    calibrated: bool,
) -> Reconstruction:
    """Run Stage 2 MLP reconstruction for ranked residual genes."""
    gene_to_idx = {g.upper(): i for i, g in enumerate(genes)}
    up_known = [g.upper() for g in up if g.upper() in gene_to_idx]
    down_known = [g.upper() for g in down if g.upper() in gene_to_idx]

    ctrl = np.asarray(ctrl_expr, dtype=np.float32)
    base = np.asarray(baseline_expr, dtype=np.float32)
    residual_vec = np.zeros_like(base, dtype=np.float32)

    if up_known or down_known:
        # 8-dim task one-hot for mean_global residual task (from CellGemma model card).
        task_oh = [0.0] * 7 + [1.0]
        feats: list[list[float]] = []
        ctrl_vals: list[float] = []
        idxs: list[int] = []
        for is_up, g_list in ((1.0, up_known), (0.0, down_known)):
            for rank, g in enumerate(g_list):
                idx = gene_to_idx[g]
                feats.append(
                    [is_up, float(rank), float(len(up_known)), float(len(down_known))] + task_oh
                )
                ctrl_vals.append(float(base[idx]))
                idxs.append(idx)
        decoder.eval()
        with torch.no_grad():
            deltas = decoder(
                torch.tensor(feats, dtype=torch.float32),
                torch.tensor(ctrl_vals, dtype=torch.float32),
            )
        delta_arr = deltas.cpu().numpy().reshape(-1).astype(np.float32)
        for idx, dval in zip(idxs, delta_arr, strict=True):
            residual_vec[idx] = dval

    predicted_expr = base + residual_vec
    predicted_lfc = predicted_expr - ctrl
    return Reconstruction(
        predicted_expr=predicted_expr,
        predicted_lfc=predicted_lfc,
        residual_vec=residual_vec,
        decoder_dataset=decoder_dataset,
        calibrated=calibrated,
    )
