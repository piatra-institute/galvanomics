"""Unit tests for NKCC1 in Epithelium (solver.py) and the rat corneal model (cornea.py)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from tissuebundle.validate import validate_bundle

from episolver.cornea import (
    CORNEA_TARGET_CL_MM,
    CORNEA_TARGET_NA_FRAC,
    CORNEA_TARGET_TEP_MV,
    InterventionSpec,
    ats_ions,
    build_cornea_config,
    calibrate_intact_baseline,
    equilibrate_intact_column,
)
from episolver.export import export_bundle
from episolver.geometry import build_tissue
from episolver.params import TimeSpec
from episolver.solver import Epithelium


def test_ats_baths_are_electroneutral() -> None:
    for variant in ("normal", "na_free", "cl_free", "high_k"):
        ions = ats_ions(variant, na_i=12.0, k_i=139.0, cl_i=35.0)
        ap_charge = sum(i.z * i.bath_apical for i in ions)
        bl_charge = sum(i.z * i.bath_basal for i in ions)
        cell_charge = sum(i.z * i.cell for i in ions)
        assert abs(ap_charge) < 1e-9, f"{variant} apical charge={ap_charge}"
        assert abs(bl_charge) < 1e-9, f"{variant} basal charge={bl_charge}"
        assert abs(cell_charge) < 1e-9, f"{variant} cell charge={cell_charge}"


def test_intact_baseline_calibration_hits_targets() -> None:
    bl = calibrate_intact_baseline()
    assert abs(bl.tep_mv - CORNEA_TARGET_TEP_MV) < 1e-6
    assert abs(bl.cl_i_mm - CORNEA_TARGET_CL_MM) < 1e-6
    assert abs(bl.na_current_fraction - CORNEA_TARGET_NA_FRAC) < 1e-6
    assert bl.d_na_ap > 0.0
    assert bl.d_cl_ap > 0.0
    assert bl.nkcc_alpha > 0.0
    # Intact corneal epithelial cell must sit negative to E_Cl (-35.3 mV) to secrete Cl-.
    assert bl.v_ap_v * 1e3 < -40.0
    assert bl.v_bl_v * 1e3 < -70.0


def test_solver_nkcc_conservation_and_cl_loading(tmp_path: Path) -> None:
    """Verify NKCC1 in Epithelium conserves Kirchhoff/charge and exports a valid bundle."""
    bl = calibrate_intact_baseline()
    normal = InterventionSpec(id="normal", label="Normal", short_label="Ctrl")
    st = equilibrate_intact_column(bl, normal, preincubate_s=60.0)
    # Normal baseline is already at exact steady state: concentrations must stay fixed.
    assert abs(st.cl_i_mm - CORNEA_TARGET_CL_MM) < 1e-3
    assert abs(st.tep_mv - CORNEA_TARGET_TEP_MV) < 1e-3

    # Build a small 8x8 corneal sheet for fast 3D solver + bundle export verification.
    fast_time = TimeSpec(init_dt_s=0.01, init_s=0.1, dt_s=0.01, sim_s=0.2, sample_s=0.1)
    cfg = build_cornea_config(
        "cornea-test",
        bl,
        st,
        normal,
        cols=8,
        rows=8,
        wound_radius_um=60.0,
        time_spec=fast_time,
    )
    tissue = build_tissue(cfg)
    model = Epithelium(cfg, tissue)
    frames, _ = model.run()

    assert model.diag.max_kcl_residual <= 1e-9
    assert model.diag.max_charge_error <= 1e-6
    # Intact frame 0 TEP matches calibrated 30 mV (basal positive = -frame.data["tep"]).
    tep_mv = float(-np.mean(frames[0].data["tep"]) * 1e3)
    assert abs(tep_mv - 30.0) < 0.5
    # Outward wound shunt current must be positive (stroma -> tear bath).
    assert model.wound_shunt_current_a() > 0.0

    # Exported corneal bundle passes tissuebundle validator cleanly.
    out = tmp_path / "cornea-test.tbundle"
    export_bundle(model, frames, out, None, None, overwrite=True)
    assert validate_bundle(out) == []


def test_nkcc_block_drains_intracellular_chloride() -> None:
    """Blocking basolateral NKCC1 must lower steady-state [Cl-]i toward passive equilibrium."""
    bl = calibrate_intact_baseline()
    furo = InterventionSpec(id="furo", label="Furo", short_label="Furo", nkcc_scale=0.0)
    st = equilibrate_intact_column(bl, furo, preincubate_s=1800.0)
    assert st.cl_i_mm < 25.0
    assert st.tep_mv < bl.tep_mv


def test_electrodiffusive_shunt_matches_ohmic_on_symmetric_bath() -> None:
    """For symmetric baths, GHK electrodiffusive shunts must match Ohmic shunts identically."""
    bl = calibrate_intact_baseline()
    normal = InterventionSpec(id="normal", label="Normal", short_label="Ctrl")
    st = equilibrate_intact_column(bl, normal, preincubate_s=0.0)
    fast = TimeSpec(init_dt_s=0.01, init_s=0.1, dt_s=0.01, sim_s=0.2, sample_s=0.1)

    cfg_ohm = build_cornea_config(
        "ohm", bl, st, normal, cols=8, rows=8, wound_radius_um=60.0, time_spec=fast
    )
    cfg_ghk = build_cornea_config(
        "ghk",
        bl,
        st,
        normal,
        cols=8,
        rows=8,
        wound_radius_um=60.0,
        time_spec=fast,
        electrodiffusive=True,
    )
    m_ohm = Epithelium(cfg_ohm, build_tissue(cfg_ohm))
    m_ohm.run()
    m_ghk = Epithelium(cfg_ghk, build_tissue(cfg_ghk))
    m_ghk.run()

    assert m_ghk.diag.max_kcl_residual <= 1e-9
    assert m_ghk.diag.max_charge_error <= 1e-6
    i_ohm = m_ohm.wound_shunt_current_a()
    i_ghk = m_ghk.wound_shunt_current_a()
    assert abs(i_ghk - i_ohm) / abs(i_ohm) < 1e-8


def test_electrodiffusive_asymmetric_bath_conservation_and_flux_identity() -> None:
    """Asymmetric Cl--free & high-K+ runs must conserve KCL/charge and satisfy I = F sum(z Phi)."""
    bl = calibrate_intact_baseline()
    fast = TimeSpec(init_dt_s=0.01, init_s=0.1, dt_s=0.01, sim_s=0.2, sample_s=0.1)
    for variant in ("cl_free", "high_k"):
        spec = InterventionSpec(
            id=variant, label=variant, short_label=variant, apical_bath=variant
        )
        st = equilibrate_intact_column(bl, spec, preincubate_s=60.0, electrodiffusive=True)
        cfg = build_cornea_config(
            f"asym-{variant}",
            bl,
            st,
            spec,
            cols=8,
            rows=8,
            wound_radius_um=60.0,
            time_spec=fast,
            electrodiffusive=True,
        )
        model = Epithelium(cfg, build_tissue(cfg))
        model.run()
        assert model.diag.max_kcl_residual <= 1e-9
        assert model.diag.max_charge_error <= 1e-6
        fluxes = model.wound_shunt_ion_fluxes_mol_s()
        i_from_flux = model.const.faraday * sum(
            model.z[i] * fluxes[ion] for i, ion in enumerate(model.ions)
        )
        assert abs(model.wound_shunt_current_a() - i_from_flux) < 1e-18
        if variant == "high_k":
            # 20 mM apical K+ vs 5.1 mM basal K+ must drive inward K+ influx (< 0 outward).
            assert fluxes["k"] < 0.0


def test_h2b_symmetric_invariance_missing_reference_never_false_passes(tmp_path) -> None:
    """Regression for docs/project-critique.md Defect 2: empty runs_dir must not self-compare."""
    import json

    from episolver.cornea import evaluate_symmetric_invariance

    sym_keys = ("normal", "H2_furosemide", "H2_dids", "H2_ouabain_apical", "H2_aminophylline")
    fake_results = {k: {"wound_current_uA_cm2": 100.0} for k in sym_keys}

    # 1. Empty runs directory -> MUST fail with reference_available=False (never self-compare!).
    ok_missing, payload_missing = evaluate_symmetric_invariance(fake_results, tmp_path)
    assert ok_missing is False
    assert payload_missing["reference_available"] is False
    assert payload_missing["reference_sha256"] is None

    # 2. Present reference with a 5% discrepancy -> MUST fail and record reference_sha256.
    ref_dir = tmp_path / "cornea"
    ref_dir.mkdir()
    ref_doc = {
        "reported": {
            "controls_and_sensitivity": {
                "value": {
                    "primary_runs": {
                        k: {"wound_current_uA_cm2": 95.0 if k == "normal" else 100.0}
                        for k in sym_keys
                    }
                }
            }
        }
    }
    (ref_dir / "result.json").write_text(json.dumps(ref_doc), encoding="utf-8")
    ok_mismatch, payload_mismatch = evaluate_symmetric_invariance(fake_results, tmp_path)
    assert ok_mismatch is False
    assert payload_mismatch["reference_available"] is True
    assert len(payload_mismatch["reference_sha256"]) == 64
    assert payload_mismatch["max_diff_pct"] > 5.0

    # 3. Matching reference -> PASS with SHA-256 recorded.
    ref_doc["reported"]["controls_and_sensitivity"]["value"]["primary_runs"]["normal"][
        "wound_current_uA_cm2"
    ] = 100.0
    (ref_dir / "result.json").write_text(json.dumps(ref_doc), encoding="utf-8")
    ok_match, payload_match = evaluate_symmetric_invariance(fake_results, tmp_path)
    assert ok_match is True
    assert payload_match["max_diff_pct"] == 0.0
    assert len(payload_match["reference_sha256"]) == 64


