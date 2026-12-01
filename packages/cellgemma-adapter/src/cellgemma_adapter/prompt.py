"""Exact prompt construction and output parsing for google/cellgemma-e4b.

Follows the non-conversational prompt template and formatting rules published in the
``google/cellgemma-e4b`` model card verbatim.
"""

from __future__ import annotations

from typing import Annotated, Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

EOT_TOKEN = "<turn|>"


class DrugPerturbation(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    kind: Literal["drug"] = "drug"
    name: str
    smiles: str
    concentration: str
    label: str = ""

    def render(self, kg_sentences: dict[str, str] | None = None) -> str:
        del kg_sentences
        return (
            f"Drug name: {self.name}\n"
            f"Drug SMILES: {self.smiles}\n"
            f"Concentration: {self.concentration}"
        )

    @property
    def id_label(self) -> str:
        return self.label or f"drug:{self.name}@{self.concentration}"


class CrisprKnockdown(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    kind: Literal["crispr_knockdown"] = "crispr_knockdown"
    gene: str
    kg_sentence: str | None = None
    label: str = ""

    def render(self, kg_sentences: dict[str, str] | None = None) -> str:
        sym = self.gene.upper()
        sentence = self.kg_sentence
        if sentence is None:
            if kg_sentences is None or sym not in kg_sentences:
                raise KeyError(
                    f"gene {sym!r} requires a knowledge-graph sentence from kg_sentences.json"
                )
            sentence = kg_sentences[sym]
        return f"Gene knockdown: {sentence.strip()}"

    @property
    def id_label(self) -> str:
        return self.label or f"crispr:{self.gene.upper()}"


class CytokinePerturbation(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    kind: Literal["cytokine"] = "cytokine"
    gene: str
    kg_sentence: str | None = None
    label: str = ""

    def render(self, kg_sentences: dict[str, str] | None = None) -> str:
        sym = self.gene.upper()
        sentence = self.kg_sentence
        if sentence is None:
            if kg_sentences is None or sym not in kg_sentences:
                raise KeyError(
                    f"cytokine {sym!r} requires a knowledge-graph sentence from kg_sentences.json"
                )
            sentence = kg_sentences[sym]
        text = sentence.strip()
        # Avoid doubling the gene symbol if the KG sentence already begins with it.
        upper = text.upper()
        if (
            upper == sym
            or upper.startswith(f"{sym}\n")
            or upper.startswith(f"{sym} ")
            or upper.startswith(f"{sym}:")
        ):
            return text
        return f"{sym} {text}"

    @property
    def id_label(self) -> str:
        return self.label or f"cytokine:{self.gene.upper()}"


class ClinicalPerturbation(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    kind: Literal["clinical"] = "clinical"
    treatment: str
    label: str = ""

    def render(self, kg_sentences: dict[str, str] | None = None) -> str:
        del kg_sentences
        return self.treatment.strip()

    @property
    def id_label(self) -> str:
        return self.label or f"clinical:{self.treatment}"


SinglePerturbation = Annotated[
    DrugPerturbation | CrisprKnockdown | CytokinePerturbation | ClinicalPerturbation,
    Field(discriminator="kind"),
]


class CombinatorialPerturbation(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    kind: Literal["combinatorial"] = "combinatorial"
    items: tuple[SinglePerturbation, ...]
    label: str = ""

    def model_post_init(self, _context: object) -> None:
        if len(self.items) < 2:
            raise ValueError("combinatorial perturbation requires at least two items")

    def render(self, kg_sentences: dict[str, str] | None = None) -> str:
        return "\n".join(item.render(kg_sentences) for item in self.items)

    @property
    def id_label(self) -> str:
        return self.label or "combo:" + "+".join(item.id_label for item in self.items)


PerturbationSpec = Annotated[
    DrugPerturbation
    | CrisprKnockdown
    | CytokinePerturbation
    | ClinicalPerturbation
    | CombinatorialPerturbation,
    Field(discriminator="kind"),
]


def top_genes(values: np.ndarray, genes: list[str] | tuple[str, ...], k: int = 1000) -> str:
    """Format the top-k expressed genes (> 0), highest first, as a space-separated sentence."""
    arr = np.asarray(values, dtype=np.float64)
    if arr.ndim != 1 or len(arr) != len(genes):
        raise ValueError(f"values shape {arr.shape} does not match {len(genes)} genes")
    # Stable descending sort so ties keep deterministic gene order.
    order = np.argsort(-arr, kind="mergesort")
    ranked = [genes[i].upper() for i in order if arr[i] > 0.0]
    return " ".join(ranked[:k])


def build_prompt(
    perturbation_text: str,
    genes: list[str] | tuple[str, ...],
    ctrl_expr: np.ndarray,
    baseline_expr: np.ndarray,
    top_k: int = 1000,
) -> str:
    """Build the exact CellGemma user prompt without changing section order or labels."""
    return (
        f"{PREAMBLE}\n\n{perturbation_text.strip()}\n\n"
        f"Source: {top_genes(ctrl_expr, genes, k=top_k)}\n\n"
        f"Mean Global prediction: {top_genes(baseline_expr, genes, k=top_k)}\n"
        "Target: "
    )


def wrap_gemma4_turn(prompt: str) -> str:
    """Wrap the prompt in the Gemma 4 turn format (tokenize with add_special_tokens=False)."""
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"


class ParsedResiduals(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    up: tuple[str, ...]
    down: tuple[str, ...]
    unknown: tuple[str, ...]
    duplicate_count: int


def parse_residual_genes(
    text: str, valid_genes: set[str] | frozenset[str] | dict[str, int] | None = None
) -> ParsedResiduals:
    """Parse ``+GENE`` / ``-GENE`` tokens preserving first-seen rank order.

    If ``valid_genes`` is given, symbols outside it are recorded in ``unknown`` rather than
    silently dropped.
    """
    up: list[str] = []
    down: list[str] = []
    unknown: list[str] = []
    seen_up: set[str] = set()
    seen_down: set[str] = set()
    duplicates = 0

    valid_upper = {g.upper() for g in valid_genes} if valid_genes is not None else None

    for raw in text.split():
        tok = raw.strip().rstrip(",;")
        if len(tok) < 2 or tok[0] not in ("+", "-"):
            continue
        sign, sym = tok[0], tok[1:].upper()
        if valid_upper is not None and sym not in valid_upper:
            unknown.append(tok)
            continue
        if sign == "+":
            if sym in seen_up:
                duplicates += 1
                continue
            seen_up.add(sym)
            up.append(sym)
        else:
            if sym in seen_down:
                duplicates += 1
                continue
            seen_down.add(sym)
            down.append(sym)

    return ParsedResiduals(
        up=tuple(up),
        down=tuple(down),
        unknown=tuple(unknown),
        duplicate_count=duplicates,
    )
