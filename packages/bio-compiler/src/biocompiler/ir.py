"""MLIR-inspired typed intermediate representations (Layer 4 dialects).

Five strictly separated representations prevent conflating biological goals, instrument
readouts, biophysical models, target capabilities, and provenance-linked evidence:
  1. FeatureContract  — declarative biological/physiological specification with bounds
  2. InstrumentModel  — sensor error model, shared offset, cadence, cost, and QC attrition
  3. MechanismSpec    — candidate biophysical mechanism with prior weight & frozen hash
  4. TargetManifest   — biological/computational target capabilities & lowering guards
  5. EvidenceRecord   — content-addressed 3-valued (PASS / FAIL / UNKNOWN) evaluation ledger
"""

from __future__ import annotations

import hashlib
import math
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

Verdict = Literal["PASS", "FAIL", "UNKNOWN"]
ClauseOp = Literal[
    "mean",
    "difference",
    "max_abs_difference",
    "ratio_change_pct",
    "flux_sign",
    "signed_lateral_bias",
    "persistence_after_release",
]
SensorKind = Literal[
    "exact_solver",
    "vibrating_probe",
    "kelvin_bfi",
    "flim_voltage_dye",
    "patch_clamp",
    "timelapse_microscopy",
    "empirical_table",
]


class FrozenModel(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)

    def sha256(self) -> str:
        return hashlib.sha256(self.model_dump_json().encode("utf-8")).hexdigest()


class ClauseSpec(FrozenModel):
    """One verifiable assertion inside a FeatureContract."""

    name: str = Field(min_length=1)
    operation: ClauseOp
    sites: tuple[int, ...] = ()
    edges: tuple[tuple[int, int], ...] = ()
    minimum: float | None = None
    maximum: float | None = None
    expected_sign: Literal["positive", "negative"] | None = None
    description: str = ""

    @model_validator(mode="after")
    def _validate_clause(self) -> ClauseSpec:
        if self.operation == "flux_sign":
            if self.expected_sign is None:
                raise ValueError(f"clause {self.name!r}: flux_sign requires expected_sign")
            return self
        if self.minimum is None and self.maximum is None:
            raise ValueError(f"clause {self.name!r}: at least one bound is required")
        for b in (self.minimum, self.maximum):
            if b is not None and not math.isfinite(b):
                raise ValueError(f"clause {self.name!r}: bounds must be finite")
        if self.minimum is not None and self.maximum is not None and self.minimum > self.maximum:
            raise ValueError(f"clause {self.name!r}: minimum > maximum")
        if self.operation == "mean" and not self.sites:
            raise ValueError(f"clause {self.name!r}: mean requires nonempty sites")
        if self.operation == "difference" and len(self.sites) != 2:
            raise ValueError(f"clause {self.name!r}: difference requires exactly 2 sites")
        if self.operation == "max_abs_difference" and not self.edges:
            raise ValueError(f"clause {self.name!r}: max_abs_difference requires nonempty edges")
        return self


class FeatureContract(FrozenModel):
    """Dialect 1: Declarative physiological feature specification."""

    schema_version: Literal["bio-feature/v1"] = "bio-feature/v1"
    name: str = Field(min_length=1)
    quantity: str = Field(min_length=1)
    unit: str = Field(min_length=1)
    frame: str = Field(min_length=1, description="Registered spatial/anatomical coordinate frame")
    n_sites: int = Field(ge=1)
    required_dimensions: int = Field(default=1, ge=1, le=3)
    requires_event_resolution: bool = False
    clauses: tuple[ClauseSpec, ...] = Field(min_length=1)
    description: str = ""

    @model_validator(mode="after")
    def _validate_sites_and_names(self) -> FeatureContract:
        seen: set[str] = set()
        for cl in self.clauses:
            if cl.name in seen:
                raise ValueError(f"duplicate clause name {cl.name!r}")
            seen.add(cl.name)
            for s in cl.sites:
                if not 1 <= s <= self.n_sites:
                    raise ValueError(f"clause {cl.name!r}: site {s} outside 1..{self.n_sites}")
            for a, b in cl.edges:
                if not (1 <= a <= self.n_sites and 1 <= b <= self.n_sites) or a == b:
                    raise ValueError(f"clause {cl.name!r}: invalid edge ({a}, {b})")
        return self


class InstrumentModel(FrozenModel):
    """Dialect 2: Sensor metrology, error model, acquisition cost, and QC survival."""

    name: str = Field(min_length=1)
    kind: SensorKind
    quantity: str = Field(min_length=1)
    unit: str = Field(min_length=1)
    local_error_halfwidth: float = Field(ge=0.0, description="Per-site local error half-width")
    shared_offset_bound: float | None = Field(
        default=0.0,
        description="Bound on unknown shared offset across sites; None = unbounded/relative-only",
    )
    cadence_s: float | None = Field(default=None, gt=0.0)
    setup_cost_s: float = Field(default=0.0, ge=0.0)
    acquisition_cost_s: float = Field(default=0.0, ge=0.0)
    qc_survival_rate: float = Field(default=1.0, gt=0.0, le=1.0)
    source: str = ""
    limitations: str = ""

    @model_validator(mode="after")
    def _validate_bounds(self) -> InstrumentModel:
        if self.shared_offset_bound is not None and self.shared_offset_bound < 0.0:
            raise ValueError("shared_offset_bound must be >= 0 or None")
        return self


class MechanismSpec(FrozenModel):
    """Dialect 3: Candidate biophysical mechanism for model comparison & OED."""

    id: str = Field(min_length=1)
    label: str = Field(min_length=1)
    model_family: str = Field(min_length=1)
    parameters: dict[str, float] = Field(default_factory=dict)
    prior_weight: float = Field(default=1.0, gt=0.0)
    config_sha256: str = ""
    source: str = ""


class TargetManifest(FrozenModel):
    """Dialect 4: Biological/computational target ABI and lowering capabilities."""

    target_id: str = Field(min_length=1)
    species: str = Field(min_length=1)
    preparation: str = Field(min_length=1)
    stage: str = ""
    supported_quantities: tuple[str, ...]
    spatial_dimensions: int = Field(default=3, ge=1, le=3)
    resolves_individual_events: bool = True
    min_cadence_s: float | None = Field(default=None, gt=0.0)
    energy_bounded: bool = False
    notes: str = ""


class ClauseVerdict(FrozenModel):
    name: str
    operation: ClauseOp
    verdict: Verdict
    interval: tuple[float, float] | None
    bounds: tuple[float | None, float | None]
    detail: str = ""


class EvidenceRecord(FrozenModel):
    """Dialect 5: Provenance-linked evaluation result."""

    contract_name: str
    contract_sha256: str
    target_id: str
    instrument_name: str
    source_sha256: str = ""
    verdict: Verdict
    clauses: tuple[ClauseVerdict, ...]
    unavailable: tuple[str, ...] = ()
    metadata: dict[str, Any] = Field(default_factory=dict)
