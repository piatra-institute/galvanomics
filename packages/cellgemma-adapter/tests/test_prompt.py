"""Tests for CellGemma prompt formatting, perturbation specs, and residual parsing."""

from __future__ import annotations

import numpy as np
import pytest

from cellgemma_adapter.prompt import (
    PREAMBLE,
    ClinicalPerturbation,
    CombinatorialPerturbation,
    CrisprKnockdown,
    CytokinePerturbation,
    DrugPerturbation,
    build_prompt,
    parse_residual_genes,
    top_genes,
    wrap_gemma4_turn,
)


def test_top_genes_ordering_and_zero_filtering() -> None:
    genes = ("A", "B", "C", "D")
    vals = np.array([0.0, 2.0, 5.0, 2.0], dtype=np.float32)
    # Ties keep stable order (B before D), zero is excluded.
    assert top_genes(vals, genes, k=10) == "C B D"
    assert top_genes(vals, genes, k=2) == "C B"


def test_perturbation_render_formats() -> None:
    drug = DrugPerturbation(
        name="Amiloride",
        smiles="C1(=C(N=C(C(=N1)Cl)N)N)C(=O)N=C(N)N",
        concentration="1 mM",
    )
    assert drug.render() == (
        "Drug name: Amiloride\n"
        "Drug SMILES: C1(=C(N=C(C(=N1)Cl)N)N)C(=O)N=C(N)N\n"
        "Concentration: 1 mM"
    )

    kg = {
        "SCNN1A": "SCNN1A\nSCNN1A functional SCNN1G",
        "IFNG": "encodes interferon gamma.",
        "TNF": "TNF\nTNF functional TNFRSF1A",
    }
    assert CrisprKnockdown(gene="scnn1a").render(kg) == (
        "Gene knockdown: SCNN1A\nSCNN1A functional SCNN1G"
    )
    assert CytokinePerturbation(gene="IFNG").render(kg) == "IFNG encodes interferon gamma."
    # Must not double the symbol when KG sentence already begins with "<GENE>\n".
    assert CytokinePerturbation(gene="TNF").render(kg) == "TNF\nTNF functional TNFRSF1A"
    assert ClinicalPerturbation(treatment="anti-PD1").render() == "anti-PD1"

    combo = CombinatorialPerturbation(
        items=(CrisprKnockdown(gene="SCNN1A"), CytokinePerturbation(gene="IFNG"))
    )
    assert combo.render(kg) == (
        "Gene knockdown: SCNN1A\nSCNN1A functional SCNN1G\nIFNG encodes interferon gamma."
    )


def test_crispr_missing_kg_sentence_raises() -> None:
    with pytest.raises(KeyError):
        CrisprKnockdown(gene="SCNN1A").render({})


def test_build_prompt_and_turn_wrapper() -> None:
    genes = ("G1", "G2", "G3")
    ctrl = np.array([1.0, 3.0, 0.0], dtype=np.float32)
    base = np.array([1.0, 2.0, 4.0], dtype=np.float32)
    prompt = build_prompt("Gene knockdown: G1 test.", genes, ctrl, base)
    assert prompt == (
        f"{PREAMBLE}\n\n"
        "Gene knockdown: G1 test.\n\n"
        "Source: G2 G1\n\n"
        "Mean Global prediction: G3 G2 G1\n"
        "Target: "
    )
    wrapped = wrap_gemma4_turn(prompt)
    assert wrapped.startswith("<bos><|turn>user\n")
    assert wrapped.endswith("<turn|>\n<|turn>model\n")


def test_parse_residual_genes_preserves_rank_and_tracks_unknowns() -> None:
    raw = "+TRPV3 -SCNN1A +gja1 +TRPV3, -NOPE; randomtext +CLDN1"
    parsed = parse_residual_genes(raw, valid_genes={"TRPV3", "SCNN1A", "GJA1", "CLDN1"})
    assert parsed.up == ("TRPV3", "GJA1", "CLDN1")
    assert parsed.down == ("SCNN1A",)
    assert parsed.unknown == ("-NOPE",)
    assert parsed.duplicate_count == 1
