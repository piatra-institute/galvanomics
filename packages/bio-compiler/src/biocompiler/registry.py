"""Provenance-verdicted biophysical parameter & benchmark registry (Track 2A)."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field

DEFAULT_REGISTRY_PATH = Path(__file__).resolve().parents[2] / "data" / "registry.yaml"

VerdictCode = Literal["V", "P", "U"]


class ParameterEntry(BaseModel):
    """One primary-source parameter, metrology spec, or wet-lab benchmark."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    id: str = Field(min_length=1)
    name: str = Field(min_length=1)
    category: str = Field(min_length=1)
    species: str = Field(min_length=1)
    tissue: str = Field(min_length=1)
    value: float
    unit: str = Field(min_length=1)
    uncertainty: str = ""
    verdict: VerdictCode
    source: str = Field(min_length=1)
    doi_or_url: str = ""
    notes: str = ""


class ParameterRegistry(BaseModel):
    """Validated collection of biophysical constants and benchmarks."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    schema_version: Literal["bioparams/v1"] = "bioparams/v1"
    description: str = ""
    entries: tuple[ParameterEntry, ...] = Field(min_length=1)

    def by_id(self, entry_id: str) -> ParameterEntry:
        for e in self.entries:
            if e.id == entry_id:
                return e
        raise KeyError(f"Unknown registry entry {entry_id!r}")

    def search(self, query: str) -> list[ParameterEntry]:
        """Case-insensitive substring search across id, name, category, tissue, source, notes."""
        q = query.strip().lower()
        if not q:
            return list(self.entries)
        hits: list[ParameterEntry] = []
        for e in self.entries:
            blob = " ".join(
                (e.id, e.name, e.category, e.species, e.tissue, e.unit, e.source, e.notes)
            ).lower()
            if q in blob:
                hits.append(e)
        return hits

    def nearest_benchmarks(self, tissue: str) -> list[ParameterEntry]:
        """Return all verified/partial benchmarks matching a tissue name."""
        t = tissue.strip().lower()
        return [
            e
            for e in self.entries
            if "benchmark" in e.category.lower() and t in e.tissue.lower()
        ]


def load_registry(path: Path = DEFAULT_REGISTRY_PATH) -> ParameterRegistry:
    data = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    return ParameterRegistry.model_validate(data)
