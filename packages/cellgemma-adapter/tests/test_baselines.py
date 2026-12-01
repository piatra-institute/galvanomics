"""Tests for HPA/CSV baseline loading and top-1,000 Source: panel visibility."""

from __future__ import annotations

import zipfile
from pathlib import Path

import numpy as np
import pytest

from cellgemma_adapter.baselines import (
    list_hpa_cell_types,
    load_csv_profile,
    load_hpa_cell_type,
    panel_visibility,
)


def _write_synthetic_hpa_zip(path: Path, col: str = "nCPM") -> Path:
    rows = [
        f"Gene\tGene name\tCell type\t{col}",
        "ENSG1\tKRT5\tBasal keratinocytes\t1500.0",
        "ENSG2\tKCNK1\tBasal keratinocytes\t149.0",
        "ENSG3\tSCNN1A\tBasal keratinocytes\t2.5",
        "ENSG4\tANO1\tBasal keratinocytes\t0.0",
        "ENSG5\tKRT10\tSuprabasal keratinocytes\t2200.0",
        "ENSG6\tSCNN1A\tSuprabasal keratinocytes\t35.0",
    ]
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr("rna_single_cell_type.tsv", "\n".join(rows) + "\n")
    return path


def test_hpa_loader_and_visibility(tmp_path: Path) -> None:
    zpath = _write_synthetic_hpa_zip(tmp_path / "rna_single_cell_type.tsv.zip")
    assert list_hpa_cell_types(zpath) == ["Basal keratinocytes", "Suprabasal keratinocytes"]

    basal = load_hpa_cell_type("basal keratinocytes", path=zpath)
    assert basal.matched_decoder is None
    assert basal.name == "hpa:Basal keratinocytes"
    idx_krt5 = basal.genes.index("KRT5")
    assert np.isclose(basal.expression[idx_krt5], np.log1p(1500.0))

    vis = panel_visibility(basal, top_k=2)
    # Only top 2 genes (KRT5, KCNK1) make top_k=2; SCNN1A is rank 3 (below top_k), ANO1 is zero.
    assert set(vis["in_source_top_k"]) == {"KRT5", "KCNK1"}
    assert "SCNN1A" in vis["expressed_below_top_k"]
    assert "ANO1" in vis["zero_or_absent"]


def test_hpa_missing_cell_type_raises(tmp_path: Path) -> None:
    zpath = _write_synthetic_hpa_zip(tmp_path / "rna_single_cell_type.tsv.zip")
    with pytest.raises(ValueError, match="not found"):
        load_hpa_cell_type("Nonexistent cells", path=zpath)


def test_csv_loader(tmp_path: Path) -> None:
    csv_path = tmp_path / "kc.csv"
    csv_path.write_text("gene,expression\nkrt5,100.0\nscnn1a,5.0\n", encoding="utf-8")
    prof = load_csv_profile(csv_path, apply_log1p=True)
    assert prof.matched_decoder is None
    assert prof.genes == ("KRT5", "SCNN1A")
    assert np.isclose(prof.expression[0], np.log1p(100.0))
