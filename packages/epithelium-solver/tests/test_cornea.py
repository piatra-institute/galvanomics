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
    for variant in ("normal", "na_free", "cl_free"):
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
