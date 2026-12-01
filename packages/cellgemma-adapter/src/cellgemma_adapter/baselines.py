"""Baseline single-cell / pseudobulk expression loaders and panel-visibility diagnostics.

Supports three baseline sources:
1. Bundled Hugging Face controls (``controls_sample.json`` in ``google/cellgemma-e4b``),
   where the dataset's Stage 2 ExpressionDecoder is assay-matched.
2. Human Protein Atlas (HPA) single-cell cell-type profiles (``rna_single_cell_type.tsv.zip``),
   which include ``Basal keratinocytes`` and ``Suprabasal keratinocytes`` (Stage 1 rank-only).
3. Generic CSV/TSV pseudobulk profiles exported from CELLxGENE or custom single-cell atlases
   (Stage 1 rank-only unless explicitly matched to a retrained decoder).
"""

from __future__ import annotations

import csv
import hashlib
import io
import urllib.request
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from cellgemma_adapter.decoder import DEFAULT_MODEL_ID, load_hf_json
from cellgemma_adapter.panel import BIOELECTRIC_PANEL, GeneEntry

HPA_SINGLE_CELL_URL = "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip"
PACKAGE_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_RAW_DIR = PACKAGE_ROOT / "data" / "raw"


@dataclass(frozen=True)
class BaselineProfile:
    name: str
    source: str
    assay_kind: str
    matched_decoder: str | None
    genes: tuple[str, ...]
    expression: np.ndarray  # float32 [G], log1p-normalized expression
    metadata: dict[str, Any]
    sha256: str


def _hash_profile(genes: tuple[str, ...], expr: np.ndarray) -> str:
    h = hashlib.sha256()
    h.update("\n".join(genes).encode("utf-8"))
    h.update(np.asarray(expr, dtype=np.float32).tobytes())
    return h.hexdigest()


def load_hf_control(
    dataset: str,
    cell_idx: int = 0,
    model_id: str = DEFAULT_MODEL_ID,
    revision: str | None = None,
    controls_all: dict | None = None,
) -> BaselineProfile:
    """Load one control cell from google/cellgemma-e4b's bundled controls_sample.json."""
    if controls_all is None:
        controls_all = load_hf_json("controls_sample.json", model_id=model_id, revision=revision)
    if dataset not in controls_all:
        raise KeyError(f"dataset {dataset!r} not in controls_sample.json ({sorted(controls_all)})")
    entry = controls_all[dataset]
    genes = tuple(g.upper() for g in entry["genes"])
    cells = entry["cells"]
    if not (0 <= cell_idx < len(cells)):
        raise IndexError(f"cell_idx {cell_idx} out of range for {dataset} (n={len(cells)})")
    cell = cells[cell_idx]
    expr = np.asarray(cell["expression"], dtype=np.float32)
    meta = {k: v for k, v in cell.items() if k != "expression"}
    meta["dataset"] = dataset
    meta["cell_idx"] = cell_idx
    return BaselineProfile(
        name=f"hf:{dataset}[{cell_idx}]",
        source=f"{model_id}:controls_sample.json:{dataset}[{cell_idx}]",
        assay_kind=f"cellgemma_control:{dataset}",
        matched_decoder=dataset,
        genes=genes,
        expression=expr,
        metadata=meta,
        sha256=_hash_profile(genes, expr),
    )


def fetch_hpa_single_cell(
    cache_dir: Path = DEFAULT_RAW_DIR / "hpa",
    url: str = HPA_SINGLE_CELL_URL,
    overwrite: bool = False,
) -> Path:
    """Download and cache Human Protein Atlas rna_single_cell_type.tsv.zip."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    target = cache_dir / "rna_single_cell_type.tsv.zip"
    if target.exists() and not overwrite:
        return target
    tmp = target.with_suffix(".zip.tmp")
    with urllib.request.urlopen(url, timeout=60) as resp:  # noqa: S310
        tmp.write_bytes(resp.read())
    tmp.replace(target)
    return target


def _open_hpa_tsv(path: Path) -> io.TextIOBase:
    if path.suffix == ".zip":
        zf = zipfile.ZipFile(path)
        tsv_names = [n for n in zf.namelist() if n.endswith(".tsv")]
        if not tsv_names:
            raise ValueError(f"no .tsv file inside {path}")
        return io.TextIOWrapper(zf.open(tsv_names[0]), encoding="utf-8")
    return path.open("r", encoding="utf-8")


def list_hpa_cell_types(path: Path) -> list[str]:
    """List distinct Cell type labels in an HPA rna_single_cell_type TSV/ZIP."""
    seen: set[str] = set()
    with _open_hpa_tsv(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            ct = row.get("Cell type")
            if ct:
                seen.add(ct)
    return sorted(seen)


def load_hpa_cell_type(
    cell_type: str,
    path: Path | None = None,
    cache_dir: Path = DEFAULT_RAW_DIR / "hpa",
) -> BaselineProfile:
    """Load one Human Protein Atlas single-cell type as a log1p(nTPM) BaselineProfile.

    Because HPA nTPM scaling differs from CellGemma's fine-tuning datasets, ``matched_decoder``
    is ``None`` (Stage 1 rank-only mode by default).
    """
    source_path = path if path is not None else fetch_hpa_single_cell(cache_dir=cache_dir)
    target_lower = cell_type.strip().lower()
    # Aggregate duplicate gene symbols by max nTPM (HPA occasionally has multiple Ensembl IDs
    # per HGNC symbol).
    values: dict[str, float] = {}
    matched_label: str | None = None

    with _open_hpa_tsv(source_path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        val_col = next((c for c in ("nCPM", "nTPM") if c in fields), None)
        if val_col is None:
            raise ValueError(f"expected 'nCPM' or 'nTPM' column in {source_path}; got {fields}")
        for row in reader:
            ct = (row.get("Cell type") or "").strip()
            if ct.lower() != target_lower:
                continue
            matched_label = ct
            sym = (row.get("Gene name") or "").strip().upper()
            if not sym:
                continue
            val = float(row[val_col])
            prev = values.get(sym)
            if prev is None or val > prev:
                values[sym] = val

    if not values or matched_label is None:
        available = list_hpa_cell_types(source_path)
        raise ValueError(
            f"HPA cell type {cell_type!r} not found in {source_path}; "
            f"examples: {available[:10]} (total {len(available)})"
        )

    genes = tuple(sorted(values.keys()))
    raw_vals = np.array([values[g] for g in genes], dtype=np.float32)
    expr = np.log1p(np.maximum(0.0, raw_vals)).astype(np.float32)
    return BaselineProfile(
        name=f"hpa:{matched_label}",
        source=f"HPA rna_single_cell_type ({source_path.name}): {matched_label}",
        assay_kind=f"hpa_single_cell_{val_col.lower()}_log1p",
        matched_decoder=None,
        genes=genes,
        expression=expr,
        metadata={
            "cell_type": matched_label,
            "n_genes": len(genes),
            "n_nonzero": int((raw_vals > 0).sum()),
            "transform": f"log1p({val_col})",
            "licence": "CC BY-SA 3.0 (Human Protein Atlas)",
        },
        sha256=_hash_profile(genes, expr),
    )


def load_csv_profile(
    path: Path,
    name: str | None = None,
    gene_col: str = "gene",
    expr_col: str = "expression",
    apply_log1p: bool = False,
    delimiter: str | None = None,
) -> BaselineProfile:
    """Load a generic two-column pseudobulk CSV or TSV profile (Stage 1 rank-only)."""
    sep = delimiter or ("\t" if path.suffix.lower() == ".tsv" else ",")
    values: dict[str, float] = {}
    with path.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter=sep)
        if reader.fieldnames is None or gene_col not in reader.fieldnames:
            raise ValueError(f"column {gene_col!r} not found in {path} ({reader.fieldnames})")
        if expr_col not in reader.fieldnames:
            raise ValueError(f"column {expr_col!r} not found in {path} ({reader.fieldnames})")
        for row in reader:
            sym = (row[gene_col] or "").strip().upper()
            if not sym:
                continue
            val = float(row[expr_col])
            prev = values.get(sym)
            if prev is None or val > prev:
                values[sym] = val

    if not values:
        raise ValueError(f"no gene rows found in {path}")
    genes = tuple(sorted(values.keys()))
    arr = np.array([values[g] for g in genes], dtype=np.float32)
    if apply_log1p:
        arr = np.log1p(np.maximum(0.0, arr)).astype(np.float32)
    return BaselineProfile(
        name=name or f"csv:{path.stem}",
        source=str(path),
        assay_kind="custom_pseudobulk",
        matched_decoder=None,
        genes=genes,
        expression=arr,
        metadata={
            "n_genes": len(genes),
            "n_nonzero": int((arr > 0).sum()),
            "apply_log1p": apply_log1p,
        },
        sha256=_hash_profile(genes, arr),
    )


def panel_visibility(
    profile: BaselineProfile,
    panel: tuple[GeneEntry, ...] = BIOELECTRIC_PANEL,
    top_k: int = 1000,
) -> dict[str, Any]:
    """Report which curated bioelectric genes make CellGemma's top-k Source: sentence.

    This is check G5's core diagnostic: genes expressed below rank 1,000 are absent from the
    input ``Source:`` sentence even when they exist in the cell's transcriptome.
    """
    arr = np.asarray(profile.expression, dtype=np.float64)
    order = np.argsort(-arr, kind="mergesort")
    ranks: dict[str, int] = {}
    rank_idx = 0
    for i in order:
        if arr[i] <= 0.0:
            break
        rank_idx += 1
        ranks[profile.genes[i].upper()] = rank_idx

    gene_to_idx = {g.upper(): i for i, g in enumerate(profile.genes)}
    per_gene: dict[str, dict[str, Any]] = {}
    in_top_k: list[str] = []
    expressed_below_k: list[str] = []
    zero_or_absent: list[str] = []

    for entry in panel:
        sym = entry.symbol
        idx = gene_to_idx.get(sym)
        expr_val = float(arr[idx]) if idx is not None else None
        rank = ranks.get(sym)
        visible = rank is not None and rank <= top_k
        if visible:
            in_top_k.append(sym)
        elif rank is not None:
            expressed_below_k.append(sym)
        else:
            zero_or_absent.append(sym)
        per_gene[sym] = {
            "category": entry.category,
            "evidence": entry.evidence,
            "expression": expr_val,
            "rank": rank,
            "in_source_top_k": visible,
        }

    return {
        "profile": profile.name,
        "top_k": top_k,
        "total_panel_genes": len(panel),
        "in_source_top_k_count": len(in_top_k),
        "expressed_below_top_k_count": len(expressed_below_k),
        "zero_or_absent_count": len(zero_or_absent),
        "in_source_top_k": in_top_k,
        "expressed_below_top_k": expressed_below_k,
        "zero_or_absent": zero_or_absent,
        "per_gene": per_gene,
    }
