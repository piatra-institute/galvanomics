"""Tests for Stage 2 ExpressionDecoder invariants and mean-shift baseline computation."""

from __future__ import annotations

import numpy as np
import torch

from cellgemma_adapter.decoder import (
    ExpressionDecoder,
    compute_mean_shift_baseline,
    reconstruct_expression,
)


def test_mean_shift_baseline_clamps_to_zero() -> None:
    genes = ("SCNN1A", "KCNK1", "ANO1")
    ctrl = np.array([1.0, 0.2, 0.0], dtype=np.float32)
    deltas = {"SCNN1A": 0.5, "KCNK1": -1.0}  # ANO1 missing
    base, missing = compute_mean_shift_baseline(genes, ctrl, deltas)
    assert missing == 1
    assert np.allclose(base, np.array([1.5, 0.0, 0.0], dtype=np.float32))


def test_expression_decoder_zero_residual_and_nonnegativity() -> None:
    torch.manual_seed(42)
    dec = ExpressionDecoder(input_dim=12, hidden_dims=[32, 16]).eval()

    genes = ("SCNN1A", "KCNK1", "ANO1", "TRPV3", "GJA1")
    ctrl = np.array([0.0, 1e-4, 0.5, 2.0, 6.0], dtype=np.float32)
    base = np.array([0.0, 1e-4, 0.6, 1.9, 6.1], dtype=np.float32)

    r0 = reconstruct_expression((), (), genes, ctrl, base, dec, "synth", calibrated=True)
    assert np.allclose(r0.predicted_expr, base)
    assert np.allclose(r0.residual_vec, 0.0)
    assert np.allclose(r0.predicted_lfc, base - ctrl)

    # Even under strongly negative raw MLP outputs, baseline + delta must stay >= 0.
    with torch.no_grad():
        dec.mlp[-1].bias.fill_(-50.0)
    r_neg = reconstruct_expression(
        ("TRPV3",), ("SCNN1A", "KCNK1", "ANO1", "GJA1"), genes, ctrl, base, dec, "synth", True
    )
    assert np.all(np.isfinite(r_neg.predicted_expr))
    assert float(r_neg.predicted_expr.min()) >= -1e-6
