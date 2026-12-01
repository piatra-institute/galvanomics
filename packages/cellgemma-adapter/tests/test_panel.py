"""Tests for the curated bioelectric gene panel and episolver target mapping."""

from __future__ import annotations

from episolver.channels import CHANNELS

from cellgemma_adapter.panel import (
    BIOELECTRIC_PANEL,
    CORE_TRANSPORT_SYMBOLS,
    MODIFIER_TARGETS,
    PANEL_BY_SYMBOL,
    bridge_eligible,
)


def test_panel_symbols_unique_and_uppercase() -> None:
    symbols = [e.symbol for e in BIOELECTRIC_PANEL]
    assert len(symbols) == len(set(symbols))
    assert all(s == s.upper() for s in symbols)
    assert len(CORE_TRANSPORT_SYMBOLS) >= 25


def test_modifier_targets_match_episolver_channels() -> None:
    # Every channel-type Modifier target (besides nkcc, base_cl, base_na) must exist in episolver.
    channel_targets = MODIFIER_TARGETS - {"nkcc", "base_cl", "base_na"}
    assert channel_targets == set(CHANNELS)


def test_guardrails_block_mrna_only_and_absent_genes_by_default() -> None:
    # Kv3.4 (KCNC4) is mRNA-only; NKCC1 (SLC12A2) and CFTR are absent in human epidermis.
    for sym in ("KCNC4", "SCN5A", "SLC12A2", "CFTR"):
        entry = PANEL_BY_SYMBOL[sym]
        assert not bridge_eligible(entry, include_unverified=False)
        assert bridge_eligible(entry, include_unverified=True)

    # Verified current / structural targets are eligible by default.
    for sym in ("SCNN1A", "KCNK1", "ANO1", "TRPV3", "ATP1A1", "GJA1", "CLDN1"):
        assert bridge_eligible(PANEL_BY_SYMBOL[sym], include_unverified=False)

    # Stratum/migration markers have no episolver target and are never eligible.
    for sym in ("KRT5", "KRT10", "FLG", "EGFR"):
        assert not bridge_eligible(PANEL_BY_SYMBOL[sym], include_unverified=False)
        assert not bridge_eligible(PANEL_BY_SYMBOL[sym], include_unverified=True)
