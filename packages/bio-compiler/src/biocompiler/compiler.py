"""Declarative YAML bio-program compiler: lowering -> cached 3D physics -> 3-valued verdict."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

import yaml
from episolver.cornea import (
    CORNEA_RT_OHM_CM2,
    InterventionSpec,
    build_cornea_config,
    calibrate_intact_baseline,
    equilibrate_intact_column,
    measure_cornea_observables,
)
from episolver.export import export_bundle
from episolver.geometry import build_tissue
from episolver.params import TimeSpec
from episolver.sender import SenderSpec, SyntheticSender, run_with_sender, x_binned_profile
from episolver.solver import Epithelium
from pydantic import BaseModel, ConfigDict, Field
from tissuebundle.validate import validate_bundle

from biocompiler.cache import IncrementalDAG
from biocompiler.contracts import evaluate_contract, verify_lowering
from biocompiler.ir import FeatureContract, InstrumentModel, TargetManifest
from biocompiler.memory import build_memory_sheet_config
from biocompiler.metrology import (
    EXACT_SOLVER_VMEM,
    FLIM_OPTICAL_ANCHORED,
    FLIM_OPTICAL_RELATIVE,
    PATCH_CLAMP_VMEM,
    VIBRATING_PROBE_CORNEA,
)
from biocompiler.registry import load_registry
from biocompiler.rehearsal import build_rehearsal_sheet_config

TargetKey = Literal[
    "cornea_rat_10x10",
    "cornea_rat_30x30",
    "neuroepithelial_12x6",
    "memory_kir21_12x6",
]

INSTRUMENT_PRESETS: dict[str, InstrumentModel] = {
    "exact_solver_vmem": EXACT_SOLVER_VMEM,
    "patch_clamp_vmem": PATCH_CLAMP_VMEM,
    "flim_hek293t_anchored": FLIM_OPTICAL_ANCHORED,
    "flim_relative_unanchored": FLIM_OPTICAL_RELATIVE,
    "vibrating_probe_cornea": VIBRATING_PROBE_CORNEA,
}

TARGET_MANIFESTS: dict[TargetKey, TargetManifest] = {
    "cornea_rat_10x10": TargetManifest(
        target_id="cornea_rat_10x10",
        species="Rattus norvegicus",
        preparation="10x10 3D GHK electrodiffusive corneal epithelium (fast design grid)",
        supported_quantities=("wound_current_change_pct", "transmembrane_voltage"),
        spatial_dimensions=3,
        resolves_individual_events=False,
        energy_bounded=True,
    ),
    "cornea_rat_30x30": TargetManifest(
        target_id="cornea_rat_30x30",
        species="Rattus norvegicus",
        preparation="30x30 3D GHK electrodiffusive corneal epithelium (full H2b grid)",
        supported_quantities=("wound_current_change_pct", "transmembrane_voltage"),
        spatial_dimensions=3,
        resolves_individual_events=False,
        energy_bounded=True,
    ),
    "neuroepithelial_12x6": TargetManifest(
        target_id="neuroepithelial_12x6",
        species="Homo sapiens (in-silico rehearsal)",
        preparation="12x6 3D hexagonal passive-leak coupled sheet + synthetic sender",
        supported_quantities=("transmembrane_voltage",),
        spatial_dimensions=3,
        resolves_individual_events=True,
        energy_bounded=True,
    ),
    "memory_kir21_12x6": TargetManifest(
        target_id="memory_kir21_12x6",
        species="Homo sapiens (in-silico rehearsal)",
        preparation="12x6 3D hexagonal Kir2p1+Nav1p3 bistable memory sheet + synthetic sender",
        supported_quantities=("transmembrane_voltage",),
        spatial_dimensions=3,
        resolves_individual_events=True,
        energy_bounded=True,
    ),
}


class BioProgram(BaseModel):
    """Declarative bioelectric simulation + metrology verification program."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    schema_version: Literal["bio-program/v1"] = "bio-program/v1"
    name: str = Field(min_length=1)
    description: str = ""
    target: TargetKey
    instrument: str | InstrumentModel
    intervention: dict[str, Any] = Field(default_factory=dict)
    contract: FeatureContract


def resolve_instrument(spec: str | InstrumentModel) -> InstrumentModel:
    if isinstance(spec, InstrumentModel):
        return spec
    if spec not in INSTRUMENT_PRESETS:
        raise ValueError(
            f"Unknown instrument preset {spec!r}; known: {sorted(INSTRUMENT_PRESETS)}"
        )
    return INSTRUMENT_PRESETS[spec]


def load_program(path: Path) -> BioProgram:
    data = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    return BioProgram.model_validate(data)


def _execute_cornea_program(
    program: BioProgram,
    bundle_out: Path | None,
) -> dict[str, Any]:
    iv = program.intervention
    fast = program.target == "cornea_rat_10x10"
    cols = 10 if fast else 30
    rows = 10 if fast else 30
    wound_r = 75.0 if fast else 100.0
    tspec = (
        TimeSpec(init_dt_s=0.01, init_s=0.15, dt_s=0.01, sim_s=0.8, sample_s=0.4)
        if fast
        else TimeSpec(init_dt_s=0.01, init_s=0.2, dt_s=0.01, sim_s=2.0, sample_s=0.2)
    )
    bl = calibrate_intact_baseline(rt_ohm_cm2=float(iv.get("rt_ohm_cm2", CORNEA_RT_OHM_CM2)))
    ctrl_spec = InterventionSpec(id="ctrl", label="Normal ATS control", short_label="Ctrl")
    trt_spec = InterventionSpec(
        id=program.name,
        label=program.description or program.name,
        short_label=program.name[:12],
        apical_bath=str(iv.get("apical_bath", "normal")),
        d_na_scale=float(iv.get("d_na_scale", 1.0)),
        d_cl_scale=float(iv.get("d_cl_scale", 1.0)),
        nkcc_scale=float(iv.get("nkcc_scale", 1.0)),
        pump_bl_scale=float(iv.get("pump_bl_scale", 1.0)),
        pump_ap_scale=float(iv.get("pump_ap_scale", 0.0)),
    )
    pre_s = float(iv.get("preincubate_s", 1800.0))
    ext_cl = float(iv.get("ext_cl_fmax", 1.0))
    ext_na = float(iv.get("ext_na_fmax", 1.0))

    st0 = equilibrate_intact_column(bl, ctrl_spec, preincubate_s=0.0, electrodiffusive=True)
    st1 = equilibrate_intact_column(
        bl,
        trt_spec,
        preincubate_s=pre_s,
        electrodiffusive=True,
        ext_cl_fmax=ext_cl,
        ext_na_fmax=ext_na,
    )
    cfg0 = build_cornea_config(
        f"{program.name}-ctrl",
        bl,
        st0,
        ctrl_spec,
        cols=cols,
        rows=rows,
        wound_radius_um=wound_r,
        time_spec=tspec,
        electrodiffusive=True,
    )
    cfg1 = build_cornea_config(
        f"{program.name}-trt",
        bl,
        st1,
        trt_spec,
        cols=cols,
        rows=rows,
        wound_radius_um=wound_r,
        time_spec=tspec,
        electrodiffusive=True,
        ext_cl_fmax=ext_cl,
        ext_na_fmax=ext_na,
    )
    m0 = Epithelium(cfg0, build_tissue(cfg0))
    f0, _ = m0.run()
    obs0 = measure_cornea_observables(m0, f0)

    m1 = Epithelium(cfg1, build_tissue(cfg1))
    f1, _ = m1.run()
    obs1 = measure_cornea_observables(m1, f1)
    eb1 = m1.energy_budget()

    bundle_errors: list[str] = []
    if bundle_out is not None:
        export_bundle(m1, f1, bundle_out, config_path=None, config_sha256=None, overwrite=True)
        bundle_errors = validate_bundle(bundle_out)

    wound_pct = (obs1["wound_current_uA_cm2"] / obs0["wound_current_uA_cm2"] - 1.0) * 100.0
    tep_0d_pct = (obs1["intact_tep_mV"] / obs0["intact_tep_mV"] - 1.0) * 100.0
    if program.contract.quantity == "wound_current_change_pct":
        values = [wound_pct]
    else:
        values = [obs1["intact_vmem_apical_mV"]]

    return {
        "values": values,
        "observables": {
            "control_wound_current_uA_cm2": round(obs0["wound_current_uA_cm2"], 3),
            "treated_wound_current_uA_cm2": round(obs1["wound_current_uA_cm2"], 3),
            "wound_current_change_pct": round(wound_pct, 2),
            "control_intact_tep_mV": round(obs0["intact_tep_mV"], 2),
            "treated_intact_tep_mV": round(obs1["intact_tep_mV"], 2),
            "tep_0d_comparator_pct": round(tep_0d_pct, 2),
            "max_kcl_residual": max(obs0["max_kcl_residual"], obs1["max_kcl_residual"]),
            "max_charge_error": max(obs0["max_charge_error"], obs1["max_charge_error"]),
        },
        "energy_budget": eb1.to_dict(),
        "bundle_validation_errors": bundle_errors,
        "tissue_tag": "corneal_epithelium",
    }


def _execute_sheet_program(
    program: BioProgram,
    bundle_out: Path | None,
) -> dict[str, Any]:
    iv = program.intervention
    cols = int(iv.get("cols", 12))
    rows = int(iv.get("rows", 6))
    is_mem = program.target == "memory_kir21_12x6"
    if is_mem:
        cfg = build_memory_sheet_config(program.name, cols=cols, rows=rows, use_bistable=True)
        default_base = 0.0
        default_fold = 4.0
        default_sim = 4.0
    else:
        cfg = build_rehearsal_sheet_config(program.name, cols=cols, rows=rows)
        default_base = 1.0
        default_fold = 10.0
        default_sim = 2.0

    erase_raw = iv.get("erase_window_s")
    erase_win = (float(erase_raw[0]), float(erase_raw[1])) if erase_raw is not None else None
    spec = SenderSpec(
        mode=str(iv.get("mode", "forward")),  # type: ignore[arg-type]
        base_scale=float(iv.get("base_scale", default_base)),
        max_fold=float(iv.get("max_fold", default_fold)),
        cue_off_s=float(iv["cue_off_s"]) if iv.get("cue_off_s") is not None else None,
        fuel_decay_rate_s=float(iv.get("fuel_decay_rate_s", 0.0)),
        transition_width_um=float(iv.get("transition_width_um", 12.0)),
        erase_window_s=erase_win,
        erase_scale=float(iv.get("erase_scale", 0.0)),
        erase_channel=str(iv["erase_channel"]) if iv.get("erase_channel") else None,
    )
    m = Epithelium(cfg, build_tissue(cfg))
    sender = SyntheticSender(spec, m.tissue.centres_um)
    frames, samples = run_with_sender(
        m,
        sender,
        init_s=float(iv.get("init_s", 0.5)),
        init_dt_s=5e-3,
        sim_s=float(iv.get("sim_s", default_sim)),
        dt_s=5e-3,
        sample_s=0.25,
    )
    bundle_errors: list[str] = []
    if bundle_out is not None:
        export_bundle(m, frames, bundle_out, config_path=None, config_sha256=None, overwrite=True)
        bundle_errors = validate_bundle(bundle_out)

    v_mv = m.vmem("apical") * 1e3
    bc, vals = x_binned_profile(
        m.tissue.centres_um, v_mv, n_bins=program.contract.n_sites, alive=m.alive
    )
    eb = m.energy_budget()
    return {
        "values": [float(v) for v in vals],
        "observables": {
            "x_bin_centres_um": [round(float(x), 2) for x in bc],
            "profile_mV": [round(float(v), 3) for v in vals],
            "final_step_mV": round(samples[-1].step_mv, 3),
            "final_sheet_mean_mV": round(samples[-1].sheet_mean_mv, 3),
            "final_active_fraction": samples[-1].active_fraction,
            "max_kcl_residual": float(m.diag.max_kcl_residual),
            "max_charge_error": float(m.diag.max_charge_error),
        },
        "energy_budget": eb.to_dict(),
        "bundle_validation_errors": bundle_errors,
        "tissue_tag": "forebrain_assembloid",
    }


def compile_and_run(
    program: BioProgram,
    *,
    dag: IncrementalDAG | None = None,
    bundle_out: Path | None = None,
) -> dict[str, Any]:
    """Type-check lowering, run cached 3D physics, and return a 3-valued EvidenceRecord bundle."""
    target = TARGET_MANIFESTS[program.target]
    instrument = resolve_instrument(program.instrument)
    # 1. Fail fast BEFORE any simulation if dialect lowering is illegal!
    verify_lowering(program.contract, target, instrument)

    dag = dag or IncrementalDAG()
    dag.reset_stats()
    prog_json = program.model_dump_json()
    spec_key, _ = dag.leaf(f"program:{program.name}", prog_json)

    def _run() -> dict[str, Any]:
        if program.target.startswith("cornea_rat"):
            return _execute_cornea_program(program, bundle_out)
        return _execute_sheet_program(program, bundle_out)

    sim_key, sim_out = dag.compute(f"sim:{program.name}", {"spec": spec_key}, _run)
    cache_hit = f"sim:{program.name}" in dag.stats.reused

    evidence = evaluate_contract(
        program.contract,
        target,
        instrument,
        sim_out["values"],
        source_sha256=sim_key,
    )
    registry = load_registry()
    nearest = [
        {
            "id": e.id,
            "name": e.name,
            "value": e.value,
            "unit": e.unit,
            "verdict": e.verdict,
            "source": e.source,
        }
        for e in registry.nearest_benchmarks(sim_out["tissue_tag"])
    ]
    return {
        "program_name": program.name,
        "program_sha256": spec_key,
        "target_id": target.target_id,
        "instrument_name": instrument.name,
        "cache_hit": cache_hit,
        "verdict": evidence.verdict,
        "evidence": evidence.model_dump(mode="json"),
        "observables": sim_out["observables"],
        "energy_budget": sim_out["energy_budget"],
        "bundle_validation_errors": sim_out["bundle_validation_errors"],
        "nearest_benchmarks": nearest,
    }
